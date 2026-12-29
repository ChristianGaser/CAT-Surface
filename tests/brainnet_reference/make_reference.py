"""The reference values of tests/test_brainnet.c, from T1Prep's own code.

Prints the tables of the test.  REFERENCE: T1Prep's BrainExtraction
(stages/skullstrip.py) with the stand-in networks of the test in place of the
trained ones, on the test's synthetic heads.  BOXES: its box of the head for
blocks whose centre or size ends in .5.  NEAREST: voxels torch's mode
"nearest-exact" takes where double precision would take another one.  LABEL:
voxels of the label map of BrainSegmentation (stages/segmentation.py), again
with stand-in networks.  INTENSITY: its scaling of the image.  Needs T1Prep 0.9.10,
the last release with this code in Python (pip install T1Prep==0.9.10):

    python tests/brainnet_reference/make_reference.py
"""

import nibabel as nib
import numpy as np
import torch
import torch.nn.functional as F
from t1prep._intensity import scale_intensity
from t1prep.stages import segmentation
from t1prep.stages.skullstrip import BrainExtraction, _bounding_box
from t1prep.utils import reoriented_nifti


def head(dims):
    """The head of the test in RAS order (make_head() there)."""
    g = [2 * np.arange(n, dtype=np.int64) - (n - 1) for n in dims]
    x, y, z = np.meshgrid(*g, indexing="ij")
    nx, ny, nz = (np.int64(n) for n in dims)

    def inside(cx, cy, cz, r):
        """Ellipsoid of r percent of the half axes around a centre in percent."""
        # the products are exact; their squares need double on the working grid
        a = ((100 * x - cx * nx) * ny * nz).astype(np.float64)
        b = ((100 * y - cy * ny) * nx * nz).astype(np.float64)
        c = ((100 * z - cz * nz) * nx * ny).astype(np.float64)
        return a * a + b * b + c * c <= float(r * r) * float(nx * ny * nz) ** 2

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


def coarse_network(x):
    """The stand-in of the coarse network: three times the image, up to 3."""
    return 3 * x.clamp(0, 1)


def patch_network(i):
    """The stand-in of patch network i: it shows which network saw which side."""

    def run(x):
        side = torch.arange(128, dtype=torch.float32)[None, None, :, None, None]
        label = 0.5 * (3 * x[:, :1].clamp(0, 1) + x[:, 1:])
        return label * (1 + 0.01 * i) + 0.001 * side * (label > 0.5)

    return run


def label_table():
    """(x, y, z, label) of voxels all over the working grid."""
    stage = segmentation.BrainSegmentation.__new__(segmentation.BrainSegmentation)
    stage.device = torch.device("cpu")
    stage.coarse_model = coarse_network
    stage.patch_models = [patch_network(i) for i in range(18)]
    corners = np.loadtxt(segmentation.PATCHES_CSV, delimiter=",", skiprows=1, dtype=int)
    stage.patch_slices = [
        (slice(None),) * 2 + tuple(slice(int(c), int(c) + 128) for c in corner)
        for corner in corners
    ]
    stage.patch_weights = segmentation._patch_weights(
        stage.patch_slices, (336, 384, 336), (128,) * 3, 30.0 * torch.ones(3)
    )
    stage.fill_holes, stage.chunk_conv = True, False
    img = torch.from_numpy(head((339, 411, 339)))[None, None]
    label = stage(img)[0, 0].numpy()
    rng = np.random.default_rng(0)
    inside = np.argwhere(label > 0.5)
    yield from ((*p, label[tuple(p)]) for p in inside[rng.integers(len(inside), size=24)])
    for p in ((169, 205, 169), (203, 225, 186), (0, 200, 100), (1, 15, 0), (338, 410, 338)):
        yield *p, label[p]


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
    print("LABEL")
    for x, y, z, value in label_table():
        print(f"    {{{x}, {y}, {z}, {value:.6f}f}},")
    print("INTENSITY")
    ramp = scale_intensity(torch.arange(-100, 4900, dtype=torch.float32) ** 2 / 1000)
    for i in (0, 100, 101, 1000, 4000, 4870, 4880, 4999):
        print(f"    {{{i}, {ramp[i].item():.7f}f}},")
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
