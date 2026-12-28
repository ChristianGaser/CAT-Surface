"""The reference values of tests/test_brainnet.c, from T1Prep's own code.

Prints three tables of the test.  REFERENCE: T1Prep's BrainExtraction
(stages/skullstrip.py) with the stand-in networks of the test in place of the
trained ones, on the test's synthetic heads.  BOXES: its box of the head for
blocks whose centre or size ends in .5.  NEAREST: voxels torch's mode
"nearest-exact" takes where double precision would take another one.  Needs an
environment in which T1Prep runs:

    python tests/brainnet_reference/make_reference.py
"""

import nibabel as nib
import numpy as np
import torch
import torch.nn.functional as F
from t1prep.stages.skullstrip import BrainExtraction, _bounding_box
from t1prep.utils import reoriented_nifti


def head(dims):
    """The head of the test in RAS order (make_head() there); all integers."""
    g = [2 * np.arange(n, dtype=np.int64) - (n - 1) for n in dims]
    x, y, z = np.meshgrid(*g, indexing="ij")
    nx, ny, nz = (np.int64(n) for n in dims)

    def inside(cx, cy, cz, r):
        """Ellipsoid of r percent of the half axes around a centre in percent."""
        a = (100 * x - cx * nx) ** 2 * (ny * nz) ** 2
        b = (100 * y - cy * ny) ** 2 * (nx * nz) ** 2
        c = (100 * z - cz * nz) ** 2 * (nx * ny) ** 2
        return (a + b + c).astype(np.float64) <= float(r * r) * float(nx * ny * nz) ** 2

    img = np.zeros(dims, dtype=np.float32)
    img[inside(5, -3, 8, 80)] = 40  # scalp
    img[inside(5, -3, 8, 72)] = 15  # skull
    img[inside(5, -3, 8, 62)] = 100  # brain
    img[inside(20, 10, 10, 8)] = 0  # a hole in it
    img[inside(-62, -3, 8, 4)] = 100  # an island in the skull
    return img


def fraction(x):
    """Every stand-in network: the input scaled to 0..1, as its second channel."""
    p = (x - x.min()) / (x.max() - x.min())
    return torch.cat([1 - p, p], 1)


def checksum(values):
    """FNV-1a over bytes in storage order, x fastest."""
    h = 2166136261
    for b in np.asarray(values, dtype=np.uint8).tobytes(order="F"):
        h = ((h ^ b) * 16777619) & 0xFFFFFFFF
    return h


#: dimensions in RAS order, and the axes of the stored image as nibabel codes
CASES = (((61, 97, 83), "RAS"), ((110, 128, 96), "PIL"), ((83, 70, 103), "LSA"))

#: blocks of head on the 128^3 grid, first and last plane per axis, and the
#: dimensions of the image; both in the order of the networks
BLOCKS = (
    (((10, 100), (21, 97), (33, 118)), (64, 64, 64)),
    (((3, 90), (40, 80), (50, 61)), (192, 160, 224)),
    (((0, 127), (1, 126), (20, 101)), (176, 256, 240)),
)


def nearest_table():
    """(n_in, n_out, i, voxel) where float32 and float64 disagree."""
    for n_out in (159, 189, 206, 245):
        x = torch.arange(256, dtype=torch.float32)[None, None, :, None, None]
        taken = F.interpolate(x, (n_out, 1, 1), mode="nearest-exact")[0, 0, :, 0, 0]
        for i, voxel in enumerate(taken.int().tolist()):
            if voxel != int((i + 0.5) * (256 / n_out)):
                yield 256, n_out, i, voxel


if __name__ == "__main__":
    print("BOXES")
    for block, dims in BLOCKS:
        mask = torch.zeros(128, 128, 128)
        # the first axis of the networks' order is the last one of a tensor
        mask[tuple(slice(a, b + 1) for a, b in block[::-1])] = 1
        box = _bounding_box(mask, torch.Size(dims[::-1]), 0.1)[::-1]
        planes = ", ".join(f"{{{a}, {b}}}" for a, b in block)
        print(
            f"    {{{{{planes}}}, {{{', '.join(map(str, dims))}}}, "
            f"{{{', '.join(str(s.start) for s in box)}}}, "
            f"{{{', '.join(str(s.stop - s.start) for s in box)}}}}},"
        )
    print("NEAREST")
    for row in nearest_table():
        print(f"    {{{', '.join(map(str, row))}}},")
    print("REFERENCE")
    strip = BrainExtraction.__new__(BrainExtraction)
    strip.device = torch.device("cpu")
    strip.bbox_model = lambda x: (fraction(x) > 0.3).float()
    strip.model = fraction
    for dims, codes in CASES:
        img = nib.Nifti1Image(head(dims), np.eye(4))
        ornt = nib.orientations.axcodes2ornt(codes)
        img = img.as_reoriented(nib.orientations.ornt_transform(nib.io_orientation(np.eye(4)), ornt))
        _, mask = strip(img)
        mask = np.asarray(mask.dataobj)
        ras = nib.as_closest_canonical(img)
        prob, _ = strip.probability(ras.get_fdata(dtype=np.float32).copy())
        prob = np.rint(100 * prob).astype(np.uint8)
        prob = np.asarray(reoriented_nifti(prob, img.affine, None).dataobj)
        print(
            f"    {{{{{', '.join(map(str, dims))}}}, \"{codes}\", {int(mask.sum())}, "
            f"0x{checksum(mask):08x}u, 0x{checksum(prob):08x}u}},"
        )
