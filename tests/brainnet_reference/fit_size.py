"""CAT_BRAINNET_BRAIN_ML of Include/CAT_BrainNet.h: the size of a brain mask on the
templates under T1Prep's own registration.

Runs T1Prep up to its affine registration (SANLM, skull-strip, first bias
correction, registration of the stripped brain) and prints the volume of the mask
on the templates for each scan and the mean.  Repeat scans of one brain should be
left out.  Needs T1Prep 0.9.10, the last release with that registration (pip install
T1Prep==0.9.10), and its networks:

    python tests/brainnet_reference/fit_size.py T1.nii.gz [T1.nii.gz ...]

The 1813 ml are the mean of HR075 of T1Prep's phantom (evaluation/data/phantom,
the mean of desc-snr25Rf45T4Wmh2 and desc-snr25Rf90T4) and of eleven scans of
OpenNeuro, all CC0:

    ds000030 sub-10159            ds002790 sub-0001      ds000114 sub-01 ses-test
    ds005270 sub-001              ds004711 sub-001       ds002424 sub-05 (8 years)
    ds000221 sub-010001 (MP2RAGE)                        ds003592 sub-197 (83 years)
    ds002702 sub-01 run-01 (0.8 mm)                      ds004856 sub-3005 (89 years)
    ds001942 sub-S01 run-01 (7 T)
"""

import sys

import nibabel as nib
import numpy as np
from t1prep.segment import correct_bias_field, in_ras_storage, preprocess_input
from t1prep.unified_seg import _voxels_from_grid


def template_ml(path):
    """Volume of the brain mask of the scan *path* on the templates, in ml."""
    t1, _, prep, _ = preprocess_input(nib.load(path), no_gpu=True, use_amap=False)
    strip = prep.run_bet(t1)
    brain = in_ras_storage(strip["brain"], correct_bias_field)
    affine = prep.run_affine_register(brain, strip["mask"])["affine"].values
    mask = nib.as_closest_canonical(strip["mask"])
    grid = nib.as_closest_canonical(prep.affine_template)
    # from voxels of the scan to template millimetres, by way of torch's coordinates
    to_template = (
        grid.affine
        @ _voxels_from_grid(grid.shape)
        @ np.linalg.inv(affine)
        @ np.linalg.inv(_voxels_from_grid(mask.shape))
    )
    voxels = np.count_nonzero(np.asanyarray(mask.dataobj))
    return voxels * abs(np.linalg.det(to_template[:3, :3])) / 1000


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sizes = [template_ml(path) for path in sys.argv[1:]]
    for path, ml in zip(sys.argv[1:], sizes):
        print(f"{ml:7.0f} ml  {path}")
    print(f"{np.mean(sizes):7.0f} ml  mean, {np.min(sizes):.0f} to {np.max(sizes):.0f}")
