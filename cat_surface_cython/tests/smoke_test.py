"""
Build gate for the cat_surf Cython bindings.

The generated ``cat_surf/_*.c`` sources are build artifacts and are not
tracked (see ``.gitignore``), so nothing in the repository proves that the
``.pyx`` sources still cythonize, compile, link against libCAT, and import.
This script is that proof, and it runs in CI right after the extensions are
built.

It deliberately depends on numpy only -- no pytest, no nibabel -- so it can
run in the same environment the wheel is built in.

Usage
-----
    CAT_BUILD_DIR=/path/to/CAT-Surface pip install ./cat_surface_cython
    python cat_surface_cython/tests/smoke_test.py
"""
import importlib
import json
import os
import pkgutil
import sys
import tempfile
import traceback

import numpy as np

import cat_surf
from cat_surf import cli

N = 24
VX = (1.0, 1.0, 1.0)

_failures = []


def check(name, condition, detail=""):
    """Record one assertion; keep going so a run reports every failure."""
    if condition:
        print(f"  ok   {name}")
    else:
        print(f"  FAIL {name}{(' -- ' + detail) if detail else ''}")
        _failures.append(name)


def section(title):
    print(f"\n{title}")


# ---------------------------------------------------------------------------
# 1. Every extension module imports, and the advertised API resolves.
#    This is what catches a .pyx that no longer cythonizes or links.
# ---------------------------------------------------------------------------
def test_api_surface():
    section("API surface")

    missing = [n for n in cat_surf.__all__ if not hasattr(cat_surf, n)]
    check("every name in cat_surf.__all__ resolves", not missing, str(missing))

    missing = [n for n in cli.__all__ if not hasattr(cli, n)]
    check("every name in cat_surf.cli.__all__ resolves", not missing, str(missing))

    # Importing the package pulls in every extension module; name them
    # explicitly so a failure says which one broke.
    for mod in ("_io", "_surf", "_vol", "_convert", "_volume", "_bbreg",
                "_vol2surf", "_spherical_demon", "_chain", "_segment"):
        try:
            __import__(f"cat_surf.{mod}")
            ok = True
        except Exception as exc:  # pragma: no cover
            ok = False
            print(f"       {exc}")
        check(f"cat_surf.{mod} imports", ok)

    # What an extension module defines without an underscore is public, and a
    # name that __all__ lacks is found by nobody.  _convert and _volume are
    # only there for the others.
    def defined(module):
        return {n for n, o in vars(module).items()
                if not n.startswith("_") and callable(o) and o.__module__ == module.__name__}

    public = set()
    for info in pkgutil.iter_modules(cat_surf.__path__):
        if info.name not in ("cli", "_convert", "_volume"):
            public |= defined(importlib.import_module(f"cat_surf.{info.name}"))
    missing = sorted((public | defined(cat_surf)) - set(cat_surf.__all__))
    check("every public name of the extension modules is in cat_surf.__all__",
          len(public) > 50 and not missing, str(missing))
    missing = sorted(defined(cli) - set(cli.__all__))
    check("every mirror is in cat_surf.cli.__all__", not missing, str(missing))


# ---------------------------------------------------------------------------
# 2. Sheetness separates a thin sheet from a blob and orients across it.
# ---------------------------------------------------------------------------
def test_sheetness():
    section("Hessian sheetness")

    vol = np.full((N, N, N), 2.0, np.float32)
    vol[8, :, :] = 1.0                      # thin dark sheet
    vol[15:18, 15:18, 15:18] = 1.0          # dark blob

    S, nrm = cat_surf.vol_sheetness(vol, voxelsize=VX, polarity=-1,
                                    sigma_min=0.5, sigma_max=1.0, n_scales=2,
                                    return_normal=True)

    check("response has the input shape", S.shape == (N, N, N))
    check("normals are (X, Y, Z, 3)", nrm.shape == (N, N, N, 3))
    check("thin dark sheet responds", S[8, 12, 12] > 0.5, f"{S[8, 12, 12]:.3f}")
    check("dark blob is rejected", S[16, 16, 16] < 0.2, f"{S[16, 16, 16]:.3f}")
    check("normal points across the sheet",
          abs(float(nrm[8, 12, 12, 0])) > 0.95)

    S_bright = cat_surf.vol_sheetness(vol, voxelsize=VX, polarity=1,
                                      sigma_min=0.5, sigma_max=1.0, n_scales=2)
    check("opposite polarity ignores a dark sheet", S_bright[8, 12, 12] < 0.05)


# ---------------------------------------------------------------------------
# 3. The oriented filters keep what the isotropic ones destroy -- and are
#    exact no-ops where no sheet was found.  That invariant is what makes
#    every -oriented / -oriented-filter option safe to enable,
#    so it is guarded here as well as in tests/test_sheetness.c.
# ---------------------------------------------------------------------------
def test_oriented_filters():
    section("Oriented filters")

    vol = np.full((N, N, N), 2.0, np.float32)
    vol[12, :, :] = 1.0

    ones = np.ones((N, N, N), np.float32)
    zeros = np.zeros((N, N, N), np.float32)
    nrm = np.zeros((N, N, N, 3), np.float32)
    nrm[..., 0] = 1.0

    oriented = cat_surf.vol_oriented_median(vol, sheetness=ones, normal=nrm)
    isotropic = cat_surf.vol_oriented_median(vol, sheetness=zeros, normal=nrm)

    check("isotropic median erases the sheet", isotropic[12, 12, 12] > 1.9)
    check("oriented median keeps the sheet", oriented[12, 12, 12] < 1.1)

    plain = cat_surf.vol_oriented_median(vol, sheetness=zeros, normal=nrm)
    check("median at zero sheetness is bit-identical to isotropic",
          np.array_equal(plain, isotropic))

    # The C side reads normals as normal[3*i + c] with i a Fortran index;
    # a round trip through a real estimated field checks that packing.
    _, est = cat_surf.vol_sheetness(vol, voxelsize=VX, sigma_min=0.5,
                                    sigma_max=1.0, n_scales=2,
                                    return_normal=True)
    out = cat_surf.vol_oriented_median(vol, sheetness=ones, normal=est)
    check("estimated normals round-trip through the filter",
          out.shape == vol.shape and np.isfinite(out).all())


# ---------------------------------------------------------------------------
# 4. Pre-PBT repair: opens a glued sulcus, bridges a broken blade, and does
#    neither where the evidence is absent.
# ---------------------------------------------------------------------------
def test_open_ppm_sulci():
    section("Buried sulci in the PPM")

    # Two one-voxel structures with the same amplitudes and opposite curvature:
    # a sulcal valley whose floor stops short of the isovalue, and a gyral
    # ridge.  A filter keying on "thin sheet" alone would cut both.
    ppm = np.full((N, N, N), 0.95, np.float32)
    ppm[8, :, :] = 0.60
    ppm[15, :, :] = 0.60
    ppm[16, :, :] = 0.95
    ppm[17, :, :] = 0.60

    out = cat_surf.vol_open_ppm_sulci(ppm, voxelsize=VX, isovalue=0.5,
                                      sigma_min=0.5, sigma_max=1.0, n_scales=2)

    check("buried valley is pushed below the isovalue", out[8, 12, 12] < 0.5,
          f"{out[8, 12, 12]:.3f}")
    check("gyral crest is left alone", out[16, 12, 12] == ppm[16, 12, 12])
    check("solid values are left alone", out[4, 12, 12] == ppm[4, 12, 12])
    check("no value is ever raised", bool((out <= ppm + 1e-7).all()))

    noop = cat_surf.vol_open_ppm_sulci(ppm, voxelsize=VX, isovalue=0.5,
                                       strength=0.0)
    check("strength 0 is an exact no-op", np.array_equal(noop, ppm))


def test_marching_cubes_sulci_kwargs():
    section("Marching-cubes buried-sulcus kwargs")

    import inspect
    params = inspect.signature(cat_surf.vol_marching_cubes).parameters
    for k in ("strength_sulci", "sulci_cutoff", "sulci_sheet_strength",
              "sulci_thresh", "sulci_band", "sulci_normalize", "sulci_skeleton"):
        check(f"vol_marching_cubes accepts {k}", k in params)

    # A PPM-like blob with a buried valley: the correction must run end to end
    # with the skeleton both off and on, and leave the mesh usable either way.
    zz, yy, xx = np.mgrid[0:N, 0:N, 0:N]
    r = np.sqrt((xx - N / 2.) ** 2 + (yy - N / 2.) ** 2 + (zz - N / 2.) ** 2)
    ppm = np.zeros((N, N, N), np.float32)
    ppm[r < N / 3.] = 0.95
    ppm[(np.abs(xx - N // 2) <= 0) & (r < N / 4.)] = 0.62
    aff = np.eye(4)

    for flag in (False, True):
        try:
            v, f = cat_surf.vol_marching_cubes((ppm, aff), threshold=0.5,
                                               strength_sulci=1.0,
                                               sulci_skeleton=flag)
            ok = len(v) > 0 and len(f) > 0
        except Exception as exc:  # pragma: no cover
            ok = False
            print(f"       {exc}")
        check(f"marching cubes runs with sulci_skeleton={flag}", ok)


def test_sulcal_barrier():
    section("Sulcal barrier in PBT")

    M = 64
    def build(gap_is_csf):
        v = np.ones((M, M, M), np.float32)
        v[24:40, 10:54, 10:54] = 2.0
        v[16:24, 10:54, 10:54] = 3.0
        v[40:48, 10:54, 10:54] = 3.0
        v[10:16, 10:54, 10:54] = 1.0
        v[48:54, 10:54, 10:54] = 1.0
        if gap_is_csf:
            v[30:34, 10:54, 10:54] = 1.0
        return v

    vx = (0.5, 0.5, 0.5)

    def run(vol, barrier, gmtmax=0.0):
        g, ppm, _, _ = cat_surf.vol_thickness_pbt(vol, voxelsize=vx,
                                                  sulcal_barrier=barrier,
                                                  barrier_gmtmax=gmtmax,
                                                  correct_thickness=0.0)
        prof = ppm[24:41, 32, 32]
        xs = [24 + i for i in range(len(prof) - 1)
              if (prof[i] - 0.5) * (prof[i + 1] - 0.5) < 0]
        return g, ppm, xs

    # A properly segmented sulcus splits the cortical band, so no two fronts
    # ever meet and there is nothing for the barrier to do.  That has to be an
    # exact no-op, not merely a small one -- it is what makes the option safe
    # to leave on for every subject.
    g_off, p_off, x_off = run(build(True), False)
    g_on, p_on, x_on = run(build(True), True)
    check("a segmented sulcus is left bit-identical",
          np.array_equal(g_off, g_on) and np.array_equal(p_off, p_on))

    # With the CSF lost, the distance runs across the fused grey matter and the
    # thickness follows it; the barrier has to put the missing boundary back.
    # The gate is pinned here rather than derived.  This phantom is fused
    # everywhere, so the median thickness it would derive the gate from is
    # itself measuring the fused band -- the estimator assumes glued sulci are
    # a minority, which holds on a brain (1.6% of the cortex on the subject it
    # was checked against) but not on a phantom built entirely out of them.
    gf_off, pf_off, xf_off = run(build(False), False)
    gf_on, pf_on, xf_on = run(build(False), True, gmtmax=5.0)

    # The truth is known: a bank has 6 voxels (3.0 mm), half of the fused band
    # 8 (4.0 mm).  Until the ORNLM filter was taken out of PBT the segmented
    # banks came out 1 mm too thin.
    check("the banks have their thickness, the left as the right",
          abs(g_off[27, 32, 32] - 3.0) < 0.1 and
          abs(g_off[36, 32, 32] - g_off[27, 32, 32]) < 0.01,
          f"{g_off[27, 32, 32]:.2f}, {g_off[36, 32, 32]:.2f} vs 3.00")
    check("fusing the banks overestimates the thickness",
          gf_off[27, 32, 32] > g_off[27, 32, 32] + 0.9,
          f"{gf_off[27, 32, 32]:.2f} vs {g_off[27, 32, 32]:.2f}")
    check("the barrier recovers it",
          abs(gf_on[27, 32, 32] - g_off[27, 32, 32]) < 0.3,
          f"{gf_on[27, 32, 32]:.2f} vs {g_off[27, 32, 32]:.2f}")
    # in the cortex; what is filled in around it may move by a few um
    band = build(False) == 2.0
    check("and never inflates a thickness",
          bool((gf_on <= gf_off + 1e-4)[band].all()))
    check("the central surfaces move back apart",
          len(xf_on) == 2 and len(xf_off) == 2 and
          (xf_on[1] - xf_on[0]) > (xf_off[1] - xf_off[0]),
          f"{xf_on} vs {xf_off}")


def test_barrier_gate_scales_with_thickness():
    section("Barrier gate follows the cortex")

    M = 64

    def banks(bank, fused):
        """Two banks of `bank` voxels each, fused or properly separated."""
        v = np.ones((M, M, M), np.float32)
        mid = 32
        a0, b1 = mid - 2 * bank, mid + 2 * bank
        v[a0:b1, 10:54, 10:54] = 2.0
        v[a0 - 8:a0, 10:54, 10:54] = 3.0
        v[b1:b1 + 8, 10:54, 10:54] = 3.0
        v[a0 - 14:a0 - 8, 10:54, 10:54] = 1.0
        v[b1 + 8:b1 + 14, 10:54, 10:54] = 1.0
        if not fused:
            v[mid - 1:mid + 1, 10:54, 10:54] = 1.0
        return v

    vx = (0.5, 0.5, 0.5)

    # The same factor has to work on both a thin and a thick cortex, because
    # the threshold it produces is derived from each one separately.  A fixed
    # millimetre gate can only be right for the thickness it was tuned on.
    # Measured in the cortex away from the rim of the banks: the gap takes one
    # voxel (0.5 mm) of every bank, which is what fusing them adds.
    def middle(gmt, vol):
        inner = (slice(None), slice(22, 42), slice(22, 42))
        return gmt[inner][vol[inner] == 2.0].mean()

    for bank, label in ((3, "thin"), (6, "thick")):
        g_ok, _, _, _ = cat_surf.vol_thickness_pbt(banks(bank, False), voxelsize=vx)
        g_off, _, _, _ = cat_surf.vol_thickness_pbt(banks(bank, True), voxelsize=vx)
        g_on, _, _, _ = cat_surf.vol_thickness_pbt(banks(bank, True), voxelsize=vx,
                                                   sulcal_barrier=True)
        ref = middle(g_ok, banks(bank, False))
        bad = middle(g_off, banks(bank, True))
        fixed = middle(g_on, banks(bank, True))
        check(f"{label} cortex: fusing overestimates", bad > ref + 0.4,
              f"{bad:.2f} vs {ref:.2f}")
        check(f"{label} cortex: the derived gate still catches it",
              abs(fixed - ref) < abs(bad - ref),
              f"{fixed:.2f} -> ref {ref:.2f}, was {bad:.2f}")

    # and a properly segmented cortex is untouched whatever its thickness
    for bank, label in ((3, "thin"), (6, "thick")):
        v = banks(bank, False)
        g0, p0, _, _ = cat_surf.vol_thickness_pbt(v, voxelsize=vx)
        g1, p1, _, _ = cat_surf.vol_thickness_pbt(v, voxelsize=vx, sulcal_barrier=True)
        check(f"{label} cortex: segmented case is bit-identical",
              np.array_equal(g0, g1) and np.array_equal(p0, p1))


def test_barrier_reference():
    section("Shared barrier reference")

    M = 64
    v = np.ones((M, M, M), np.float32)
    v[26:38, 10:54, 10:54] = 2.0
    v[18:26, 10:54, 10:54] = 3.0
    v[38:46, 10:54, 10:54] = 3.0
    vx = (0.5, 0.5, 0.5)
    kw = dict(sulcal_barrier=True, oriented_filter=True, n_avgs=5)

    # One kwargs dict drives both calls, so the reference is the one the run
    # would derive -- and handing it back must not change the result.
    ref = cat_surf.vol_pbt_barrier_reference(v, voxelsize=vx, **kw)
    check("the reference is a thickness in mm", 0.5 < ref < 10.0, f"{ref:.3f}")
    g0, p0, _, _ = cat_surf.vol_thickness_pbt(v, voxelsize=vx, **kw)
    g1, p1, _, _ = cat_surf.vol_thickness_pbt(v, voxelsize=vx, barrier_gmtref=ref, **kw)
    check("a given reference reproduces the derived run",
          np.array_equal(g0, g1) and np.array_equal(p0, p1))

    # the gate follows it: a smaller reference corrects more
    g2, _, _, _ = cat_surf.vol_thickness_pbt(v, voxelsize=vx, barrier_gmtref=0.5 * ref, **kw)
    check("a smaller reference corrects more", g2.sum() < g0.sum(),
          f"{g2.sum():.1f} vs {g0.sum():.1f}")

    try:
        cat_surf.vol_pbt_barrier_reference(v, voxelsize=vx, barrier_gmtfatcor=2.0)
        raised = False
    except TypeError:
        raised = True
    check("a misspelt keyword is rejected", raised)

    # repeated calls in one process are reproducible
    g3, _, _, _ = cat_surf.vol_thickness_pbt(v, voxelsize=vx, **kw)
    check("repeated runs are identical", np.array_equal(g0, g3))


def _icosphere(level, radius):
    """Subdivided icosahedron with outward-facing triangles."""
    t = (1 + 5 ** 0.5) / 2
    v = [np.array(x, float) for x in
         ([-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t],
          [0, -1, -t], [0, 1, -t], [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1])]
    f = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9],
         [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2],
         [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10],
         [8, 6, 7], [9, 8, 1]]
    for _ in range(level):
        cache = {}

        def mid(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                v.append((v[a] + v[b]) / 2)
                cache[key] = len(v) - 1
            return cache[key]

        f = [tri for a, b, c in f
             for ab, bc, ca in [(mid(a, b), mid(b, c), mid(c, a))]
             for tri in ([a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca])]
    v = np.array(v)
    return radius * v / np.linalg.norm(v, axis=1, keepdims=True), np.array(f, np.int32)


def test_surf_to_sphere_relax():
    section("surf_to_sphere(relax=True)")

    # an elongated, flattened ellipsoid: the inflation maps it unevenly
    v, f = _icosphere(4, 1.0)
    v = v * np.array([80.0, 45.0, 30.0])

    # the relaxation minimises the distance distortion: edge lengths on the
    # sphere against those on the surface, scaled to the same area
    e = np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    len0 = np.linalg.norm(v[e[:, 0]] - v[e[:, 1]], axis=1)

    def stats(sv):
        r = np.linalg.norm(sv, axis=1)
        a = np.cross(sv[f[:, 1]] - sv[f[:, 0]], sv[f[:, 2]] - sv[f[:, 0]])
        folds = int(((a * (sv[f[:, 0]] + sv[f[:, 1]] + sv[f[:, 2]])).sum(1) < 0).sum())
        ratio = np.linalg.norm(sv[e[:, 0]] - sv[e[:, 1]], axis=1) / len0
        return r.std() / r.mean(), folds, np.std(np.log2(ratio))

    plain, _ = cat_surf.surf_to_sphere(v, f, stop_at=6)
    relaxed, rf = cat_surf.surf_to_sphere(v, f, stop_at=6, relax=True)
    r_plain, folds_plain, d_plain = stats(np.asarray(plain))
    r_rel, folds_rel, d_rel = stats(np.asarray(relaxed))
    check("relaxed map keeps the mesh", np.array_equal(np.asarray(rf), f))
    check("relaxed map is a sphere", r_rel < 1e-6, f"radius cv {r_rel:.2e}")
    check("relaxed map is fold-free", folds_rel == 0, f"{folds_rel} folds")
    check("relaxation lowers the distance distortion", d_rel < d_plain,
          f"{d_plain:.3f} -> {d_rel:.3f}")
    try:
        cat_surf.surf_to_sphere(v, f, stop_at=3, relax=True)
        raised = False
    except ValueError:
        raised = True
    check("relax=True before the sphere stage is refused", raised)


def test_sphere_remove_folds():
    section("sphere_remove_folds / surf_to_sphere(remove_folds)")

    # a regular sphere as surface, mapped with a radial crease in a polar cap:
    # within 30 deg the polar angle becomes t + (cap/pi) sin(2 pi t / cap),
    # which runs backwards in the middle third, so that band is mirrored
    v, f = _icosphere(5, 100.0)
    cap = np.radians(30.0)
    theta = np.arccos(np.clip(v[:, 2] / 100.0, -1, 1))
    phi = np.arctan2(v[:, 1], v[:, 0])
    t = np.where(theta < cap, theta + cap / np.pi * np.sin(2 * np.pi * theta / cap), theta)
    creased = 100.0 * np.c_[np.sin(t) * np.cos(phi), np.sin(t) * np.sin(phi), np.cos(t)]

    def folds(sv):
        a = np.cross(sv[f[:, 1]] - sv[f[:, 0]], sv[f[:, 2]] - sv[f[:, 0]])
        return int(((a * (sv[f[:, 0]] + sv[f[:, 1]] + sv[f[:, 2]])).sum(1) < 0).sum())

    fixed, left = cat_surf.sphere_remove_folds(v, f, creased)
    fixed = np.asarray(fixed)
    outside = theta > 2 * cap
    check("creased map starts folded", folds(creased) > 0, f"{folds(creased)} folds")
    check("folds removed", left == 0 and folds(fixed) == 0,
          f"{left} left, {folds(fixed)} folds")
    check("nothing outside the creased area moves",
          np.allclose(fixed[outside], creased[outside], atol=1e-4))
    check("map stays on the sphere",
          np.abs(np.linalg.norm(fixed, axis=1) - 100.0).max() < 1e-2)
    same, left = cat_surf.sphere_remove_folds(v, f, v)
    check("fold-free map is returned unchanged",
          left == 0 and np.allclose(np.asarray(same), v, atol=1e-4))

    # surf_to_sphere runs it by default; without folds nothing changes
    e, ef = _icosphere(4, 1.0)
    e = e * np.array([80.0, 45.0, 30.0])
    plain, _ = cat_surf.surf_to_sphere(e, ef, stop_at=6, remove_folds=False)
    default, _ = cat_surf.surf_to_sphere(e, ef, stop_at=6)
    check("fold-free sphere identical with and without remove_folds",
          np.array_equal(np.asarray(plain), np.asarray(default)))


def test_sphere_map_check():
    section("sphere_map_check / SphereMapError")

    v, f = _icosphere(4, 100.0)
    st = cat_surf.sphere_map_check(v, f)
    check("sphere is a map", st["is_map"] and st["reason"] == "",
          st["reason"])
    check("sphere covers itself once",
          abs(st["degree"] - 1.0) < 1e-9 and st["folded"] == 0.0,
          f"degree {st['degree']}, folded {st['folded']}")
    mirrored = v * np.array([-1.0, 1.0, 1.0])
    check("either orientation is accepted",
          cat_surf.sphere_map_check(mirrored, f)["is_map"])
    st = cat_surf.sphere_map_check(v, f, centre=[300.0, 0.0, 0.0])
    check("seen from outside it is no map",
          not st["is_map"] and abs(st["degree"]) < 1e-9)

    # the southern half folded onto the northern, as a failed inflation
    # leaves a sphere: every point of the cap covered once each way
    cap = v.copy()
    cap[:, 2] = np.abs(cap[:, 2])
    st = cat_surf.sphere_map_check(cap, f)
    check("folded onto a cap: no map, degree 0",
          not st["is_map"] and abs(st["degree"]) < 1e-6
          and st["folded"] > 0.45 and "map degree" in st["reason"],
          st["reason"])
    bad = v.copy()
    bad[17, 1] = np.nan
    st = cat_surf.sphere_map_check(bad, f)
    check("non-finite vertex: no map",
          not st["is_map"] and st["n_nonfinite"] == 1, st["reason"])

    # the exception surf_to_sphere raises for a failed inflation is a
    # RuntimeError carrying the measures; inflating a real surface fails
    # where no synthetic one does, so only the class is checked here
    err = cat_surf.SphereMapError("x", degree=0.0, folded=0.4, coverage=0.2)
    check("SphereMapError is a RuntimeError",
          isinstance(err, RuntimeError) and err.degree == 0.0
          and err.folded == 0.4 and err.coverage == 0.2)
    e, ef = _icosphere(4, 1.0)
    sv, sf = cat_surf.surf_to_sphere(e * np.array([80.0, 45.0, 30.0]), ef,
                                     stop_at=6)
    check("surf_to_sphere output is a map",
          cat_surf.sphere_map_check(sv, sf)["is_map"])


def test_fix_self_intersect_reference():
    section("Self-intersection repair with a reference")

    # Two sheets driven through each other -- here the northern cap of a
    # sphere pushed through its southern half -- survive any smoothing; the
    # sphere they came from is the way back.
    sphere, f = _icosphere(4, 10.0)
    v = sphere.copy()
    v[v[:, 2] > 7.0, 2] -= 19.0
    before = cat_surf.count_intersections(v, f)
    plain, _ = cat_surf.fix_self_intersect(v, f)
    fixed, _ = cat_surf.fix_self_intersect(v, f, reference=sphere)
    check("the pushed cap crosses the sphere", before > 100, str(before))
    check("smoothing alone leaves crossings",
          cat_surf.count_intersections(plain, f) > 0)
    check("retreating to the reference removes them",
          cat_surf.count_intersections(fixed, f) == 0)
    check("the equator is untouched",
          np.array_equal(fixed[np.abs(sphere[:, 2]) < 3.0],
                         sphere[np.abs(sphere[:, 2]) < 3.0].astype(np.float32)))

    try:
        cat_surf.fix_self_intersect(v, f, reference=sphere[:-1])
        raised = False
    except ValueError:
        raised = True
    check("a reference of the wrong size is rejected", raised)

    with tempfile.TemporaryDirectory() as d:
        src, ref, out = (os.path.join(d, n) for n in ("in.gii", "ref.gii", "out.gii"))
        cat_surf.write_surface(src, v, f)
        cat_surf.write_surface(ref, sphere, f)
        cli.surf_fix_self_intersect(src, out, reference_file=ref)
        check("the CLI mirror passes the reference on",
              cli.surf_fix_self_intersect(out, count_only=True) == 0)


def test_pbt_front_ends_agree():
    section("PBT: the Python front-ends follow CAT_VolThicknessPbt")

    # WM core, GM band, and a WM-bright tube through the GM that the
    # blood-vessel correction removes
    x, y, z = np.meshgrid(np.arange(N), np.arange(N), np.arange(N),
                          indexing="ij")
    lab = np.ones((N, N, N), np.float32)
    lab[(x >= 6) & (x <= 17)] = 2.0
    lab[(x >= 9) & (x <= 14)] = 3.0
    tube = ((x - 7) ** 2 + (y - 12) ** 2 <= 1) & (z > 2) & (z < 21)
    lab[tube] = 3.0

    g_def, p_def, _, _ = cat_surf.vol_thickness_pbt(lab, voxelsize=VX)
    g_on, p_on, _, _ = cat_surf.vol_thickness_pbt(lab, voxelsize=VX,
                                                  oriented_filter=True)
    check("oriented_filter left unset keeps the library default (on)",
          np.array_equal(g_def, g_on) and np.array_equal(p_def, p_on))
    r_def = cat_surf.vol_pbt_barrier_reference(lab, voxelsize=VX)
    r_on = cat_surf.vol_pbt_barrier_reference(lab, voxelsize=VX,
                                              oriented_filter=True)
    check("the barrier reference keeps it too", r_def == r_on,
          f"{r_def} vs {r_on}")

    bv = cat_surf.vol_blood_vessel_correction(lab, voxelsize=VX)
    check("the phantom has a vessel for the correction to remove",
          np.any(bv[tube] != lab[tube]))
    g_raw, _, _, _ = cat_surf.vol_thickness_pbt(lab, voxelsize=VX, fast=True)
    check("the array API leaves the vessel correction to the caller",
          np.array_equal(g_raw, cat_surf.vol_thickness_pbt(
              lab, voxelsize=VX, fast=True)[0]))

    try:
        import nibabel as nib
    except ImportError:
        print("  skip the CLI mirror applies the vessel correction "
              "(needs nibabel)")
        return
    g_bv, p_bv, _, _ = cat_surf.vol_thickness_pbt(bv, voxelsize=VX, fast=True)
    with tempfile.TemporaryDirectory() as d:
        src, gmt, ppm, gmt0 = (os.path.join(d, n) for n in
                               ("seg.nii", "gmt.nii", "ppm.nii", "gmt0.nii"))
        nib.save(nib.Nifti1Image(lab, np.eye(4)), src)
        cli.vol_thickness_pbt(src, gmt, ppm, fast=True)
        cli.vol_thickness_pbt(src, gmt0, fast=True,
                              blood_vessel_correction=False)
        g_cli = np.asarray(nib.load(gmt).dataobj)
        p_cli = np.asarray(nib.load(ppm).dataobj)
        g_cli0 = np.asarray(nib.load(gmt0).dataobj)
    check("the CLI mirror applies the vessel correction, like the binary",
          np.array_equal(g_cli, g_bv) and np.array_equal(p_cli, p_bv))
    check("blood_vessel_correction=False is -no-blood-vessel-correction",
          np.array_equal(g_cli0, g_raw) and not np.array_equal(g_cli0, g_bv))


def test_option_no_ops():
    section("Backward compatibility of the new options")

    x = np.arange(N)[:, None, None]
    lab = np.where((x < 6) | (x > 17), 3.0, 2.0).astype(np.float32) \
        * np.ones((N, N, N), np.float32)
    lab[0, :, :] = 1.0

    g1, p1, _, _ = cat_surf.vol_thickness_pbt(lab, voxelsize=VX, fast=True,
                                              oriented_filter=False)
    g2, p2, _, _ = cat_surf.vol_thickness_pbt(lab, voxelsize=VX, fast=True,
                                              oriented_filter=True,
                                              oriented_strength=0.0)
    check("PBT at oriented_strength=0 is bit-identical to isotropic",
          np.array_equal(g1, g2) and np.array_equal(p1, p2))

    # The gain has to be able to amplify, not just attenuate: every consumer
    # gates on the response through a threshold, and the automatic noise scale
    # routinely leaves a real sulcus an order of magnitude below the one in
    # vol_oriented_median, which is hard at 0.5.
    sheet_vol = np.full((N, N, N), 2.0, np.float32)
    sheet_vol[12, :, :] = 1.0
    s_low = cat_surf.vol_sheetness(sheet_vol, voxelsize=VX, polarity=-1,
                                   sigma_min=0.5, sigma_max=1.0, n_scales=2,
                                   gain=0.25)
    s_high = cat_surf.vol_sheetness(sheet_vol, voxelsize=VX, polarity=-1,
                                    sigma_min=0.5, sigma_max=1.0, n_scales=2,
                                    gain=0.5)
    unclamped = s_high < 1.0
    check("sheetness gain scales the response linearly",
          np.allclose(s_high[unclamped], 2.0 * s_low[unclamped], atol=1e-5))
    check("sheetness gain never leaves [0, 1]",
          s_high.min() >= 0.0 and s_high.max() <= 1.0)
    check("a zero response stays zero at any gain",
          np.array_equal(s_high[s_low == 0.0],
                         np.zeros_like(s_high[s_low == 0.0])))

    s_up = cat_surf.vol_sheetness(sheet_vol, voxelsize=VX, polarity=-1,
                                  sigma_min=0.5, sigma_max=1.0, n_scales=2,
                                  gain=4.0)
    check("a gain above 1 lifts the response over the median threshold",
          s_low.max() <= 0.5 and s_up.max() > 0.5)


# ---------------------------------------------------------------------------
# Surface info: every reported quantity has a closed-form value on a regular
# octahedron, and the GIFTI listing has to survive a round-trip through disk.
# ---------------------------------------------------------------------------
def test_surf_info():
    section("Surface info")

    pts = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0],
                    [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=np.float64)
    tri = np.array([[0, 2, 4], [2, 1, 4], [1, 3, 4], [3, 0, 4],
                    [2, 0, 5], [1, 2, 5], [3, 1, 5], [0, 3, 5]],
                   dtype=np.int32)

    info = cat_surf.surf_info(pts, tri)

    check("V, F and E of an octahedron",
          info["n_points"] == 6 and info["n_polygons"] == 8
          and info["n_edges"] == 12)
    check("V - E + F = 2", info["euler"] == 2)
    check("genus 0, one component, closed",
          info["genus"] == 0 and info["n_components"] == 1 and info["closed"])
    check("no boundary or non-manifold edges",
          info["n_boundary_edges"] == 0 and info["n_nonmanifold_edges"] == 0)
    check("surface area is 4*sqrt(3)",
          abs(info["surface_area"] - 4.0 * np.sqrt(3.0)) < 1e-6,
          f"{info['surface_area']:.6f}")
    check("volume is 4/3", abs(info["volume"] - 4.0 / 3.0) < 1e-6,
          f"{info['volume']:.6f}")
    check("all edges have length sqrt(2)",
          abs(info["edge_mean"] - np.sqrt(2.0)) < 1e-6
          and abs(info["edge_max"] - info["edge_min"]) < 1e-9)
    check("centroid at the origin",
          np.allclose(info["centroid"], 0.0, atol=1e-9))
    check("a convex body has no self-intersections",
          info["n_self_intersections"] == 0)

    skipped = cat_surf.surf_info(pts, tri, check_intersections=False)
    check("a skipped test reports None, not zero",
          skipped["n_self_intersections"] is None
          and skipped["n_triangle_hits"] is None
          and skipped["n_intersecting_polygons"] is None)

    # an open patch: two triangles sharing one edge
    patch_pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
                         dtype=np.float64)
    patch_tri = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
    patch = cat_surf.surf_info(patch_pts, patch_tri,
                               check_intersections=False)
    check("chi of a disc is 1", patch["euler"] == 1)
    check("the patch is open, with four boundary edges",
          not patch["closed"] and patch["n_boundary_edges"] == 4)
    check("genus and volume are None when the surface is open",
          patch["genus"] is None and patch["volume"] is None)
    check("area of the unit square",
          abs(patch["surface_area"] - 1.0) < 1e-9)

    # a .gii carries the mesh in two DataArrays and may embed data next to it
    tmp = os.path.join(tempfile.gettempdir(), "cat_surf_smoke_info.gii")
    values = np.array([1.0, 2.0, 3.0, 4.0, 5.0, np.nan])
    try:
        cat_surf.write_surface(tmp, pts, tri, values=values)
        cli_info = cat_surf.cli.surf_info(tmp, check_intersections=False)

        check("the CLI mirror reproduces the array API",
              cli_info["euler"] == 2 and cli_info["n_edges"] == 12
              and abs(cli_info["surface_area"] - info["surface_area"]) < 1e-6)

        darrays = cli_info["gifti_darrays"]
        check("the embedded array is listed next to the mesh",
              darrays is not None and len(darrays) == 3, str(darrays and len(darrays)))

        shape = [d for d in (darrays or [])
                 if d["intent_name"] == "NIFTI_INTENT_SHAPE"]
        check("the shape array is found", len(shape) == 1)
        if shape:
            da = shape[0]
            check("one value per vertex", da["n_values"] == 6)
            check("the NaN is counted, not silently dropped",
                  da["n_nonfinite"] == 1)
            check("statistics skip the NaN instead of becoming nan",
                  da["mean"] is not None and abs(da["mean"] - 3.0) < 1e-5
                  and abs(da["min"] - 1.0) < 1e-5
                  and abs(da["max"] - 5.0) < 1e-5,
                  str(da["mean"]))
        mesh_arrays = [d for d in (darrays or [])
                       if d["intent_name"] in ("NIFTI_INTENT_POINTSET",
                                               "NIFTI_INTENT_TRIANGLE")]
        check("the mesh arrays carry no statistics",
              len(mesh_arrays) == 2
              and all(d["mean"] is None for d in mesh_arrays))
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


# ---------------------------------------------------------------------------
# Image calculator: the formula has to address the inputs in order, reduce
# X across them, and refuse what it cannot evaluate.
# ---------------------------------------------------------------------------
def test_vol_calc():
    section("Image calculator")

    rng = np.random.default_rng(0)
    a = rng.random((5, 6, 7))
    b = rng.random((5, 6, 7))
    c = rng.random((5, 6, 7))

    d = cat_surf.vol_calc([a, b], "i2-i1")
    check("i2-i1 is the voxel-wise difference", np.allclose(d, b - a))
    check("the result keeps the input shape", d.shape == a.shape)

    rel = cat_surf.vol_calc([a, b], "200*(i2-i1)./(i1+i2+2.220446049250313e-16)")
    check("MATLAB element-wise operators are accepted",
          np.allclose(rel, 200 * (b - a) / (a + b + np.finfo(float).eps)))

    check("median(X) reduces across the inputs",
          np.allclose(cat_surf.vol_calc([a, b, c], "median(X)"),
                      np.median(np.stack([a, b, c]), axis=0)))
    check("a C-ordered input addresses the same voxels",
          np.allclose(cat_surf.vol_calc([np.ascontiguousarray(a), b], "i1-i2"),
                      a - b))

    for bad, why in (("i3-i1", "an image that was not passed"),
                     ("i1-", "a truncated formula")):
        try:
            cat_surf.vol_calc([a, b], bad)
            raised = False
        except ValueError:
            raised = True
        check(f"{why} is a ValueError", raised)

    try:
        cat_surf.vol_calc([a, b[:, :, :3]], "i1")
        raised = False
    except ValueError:
        raised = True
    check("differing shapes are a ValueError", raised)

    # The file mirror takes a 4-D file as one input per volume, as CAT_VolCalc.
    try:
        import nibabel as nib
    except ImportError:
        print("  SKIP nibabel not installed: file-based mirror not tested")
        return
    with tempfile.TemporaryDirectory() as d:
        f3, f4, out = (os.path.join(d, n) for n in ("a.nii", "bc.nii", "out.nii"))
        nib.save(nib.Nifti1Image(a.astype(np.float32), np.eye(4)), f3)
        nib.save(nib.Nifti1Image(np.stack([b, c], axis=-1).astype(np.float32),
                                 np.eye(4)), f4)
        a32, b32, c32 = (v.astype(np.float32).astype(np.float64) for v in (a, b, c))

        cli.vol_calc(f4, out, "i2-i1")
        res = nib.load(out)
        check("a 4-D file: i1 and i2 are its volumes",
              np.allclose(res.get_fdata(), c32 - b32, atol=1e-6))
        check("the result of a 4-D input is 3-D", res.shape == a.shape)

        cli.vol_calc([f3, f4], out, "median(X)")
        check("X spans a 3-D file and the volumes of a 4-D file",
              np.allclose(nib.load(out).get_fdata(),
                          np.median(np.stack([a32, b32, c32]), axis=0), atol=1e-6))

        try:
            cli.vol_calc(f4, out, "i3")
            raised = False
        except ValueError:
            raised = True
        check("a volume that the 4-D file does not have is a ValueError", raised)


# ---------------------------------------------------------------------------
# Box morphology: a cube of side 2r+1, outside the volume is background.
# The reference is the definition, built from shifted copies of a padded mask.
# ---------------------------------------------------------------------------
def _box_reference(mask, r, erode):
    """Any (dilate) or all (erode) of the (2r+1)^3 cube; outside is background."""
    padded = np.pad(mask, r, constant_values=False)
    nx, ny, nz = mask.shape
    out = np.ones(mask.shape, bool) if erode else np.zeros(mask.shape, bool)
    for dx in range(2 * r + 1):
        for dy in range(2 * r + 1):
            for dz in range(2 * r + 1):
                shifted = padded[dx:dx + nx, dy:dy + ny, dz:dz + nz]
                out = (out & shifted) if erode else (out | shifted)
    return out


def test_box_morph():
    section("Box morphology")

    rng = np.random.default_rng(0)
    vol = rng.random((13, 11, 9)) < 0.3
    before = vol.copy()
    for r in (1, 2, 4):
        dil = _box_reference(vol, r, False)
        ero = _box_reference(vol, r, True)
        check(f"dilation by {r} is the (2r+1)^3 cube",
              np.array_equal(cat_surf.vol_box_morph(vol, "dilate", r), dil))
        check(f"erosion by {r} is the (2r+1)^3 cube",
              np.array_equal(cat_surf.vol_box_morph(vol, "erode", r), ero))
        check(f"closing by {r} is a dilation then an erosion",
              np.array_equal(cat_surf.vol_box_morph(vol, "close", r),
                             _box_reference(dil, r, True)))
        check(f"opening by {r} is an erosion then a dilation",
              np.array_equal(cat_surf.vol_box_morph(vol, "open", r),
                             _box_reference(ero, r, False)))

    out = cat_surf.vol_box_morph(vol, "dilate", 2)
    check("the result is boolean and keeps the shape",
          out.dtype == np.bool_ and out.shape == vol.shape)
    check("the input is not modified", np.array_equal(vol, before))
    check("radius 0 returns the mask", np.array_equal(
        cat_surf.vol_box_morph(vol, "erode", 0), vol))
    check("a Fortran-ordered input gives the same result", np.array_equal(
        cat_surf.vol_box_morph(np.asfortranarray(vol), "dilate", 2), out))
    check("any non-zero value is foreground", np.array_equal(
        cat_surf.vol_box_morph(vol.astype(np.uint8) * 7, "dilate", 2), out))
    single = np.zeros((9, 9, 9), bool)
    single[4, 4, 4] = True
    check("one voxel dilated by 1 is a 3x3x3 cube",
          cat_surf.vol_box_morph(single, "dilate", 1).sum() == 27)

    for args, why in (((vol, "boundary", 1), "an unknown operation"),
                      ((vol[0], "dilate", 1), "a 2-D mask")):
        try:
            cat_surf.vol_box_morph(*args)
            raised = False
        except ValueError:
            raised = True
        check(f"{why} is a ValueError", raised)


# ---------------------------------------------------------------------------
# B-spline sampling: torch's grid convention (x along the last axis), and an
# interpolation, so the voxel centres come back unchanged.
# ---------------------------------------------------------------------------
def _centres(n):
    """Normalised coordinates of the voxel centres along an axis of n voxels."""
    return np.linspace(-1.0, 1.0, n)


def test_bspline_sample():
    section("B-spline sampling")

    d, h, w = 9, 11, 13
    ramp_w = np.broadcast_to(np.arange(w, dtype=np.float32), (d, h, w)).copy()
    ramp_d = np.broadcast_to(np.arange(d, dtype=np.float32)[:, None, None],
                             (d, h, w)).copy()
    # an interior line of voxel centres along x, at y and z in the middle
    xs = _centres(w)[3:-3]
    line_x = np.stack([xs, np.zeros_like(xs), np.zeros_like(xs)], axis=-1)
    zs = _centres(d)[2:-2]
    line_z = np.stack([np.zeros_like(zs), np.zeros_like(zs), zs], axis=-1)
    check("grid x runs along the last axis of the volume",
          np.allclose(cat_surf.vol_bspline_sample(ramp_w, line_x),
                      np.arange(w)[3:-3], atol=1e-4))
    check("grid z runs along the first axis of the volume",
          np.allclose(cat_surf.vol_bspline_sample(ramp_d, line_z),
                      np.arange(d)[2:-2], atol=1e-4))

    rng = np.random.default_rng(0)
    vol = rng.random((d, h, w)).astype(np.float32) + 1.0
    zz, yy, xx = np.meshgrid(_centres(d)[1:-1], _centres(h)[1:-1],
                             _centres(w)[1:-1], indexing="ij")
    grid = np.stack([xx, yy, zz], axis=-1).astype(np.float32)
    out = cat_surf.vol_bspline_sample(vol, grid)
    check("the result has the shape of the grid without its last axis",
          out.shape == grid.shape[:-1] and out.dtype == np.float32)
    check("interior voxel centres come back unchanged",
          np.allclose(out, vol[1:-1, 1:-1, 1:-1], atol=1e-4))
    check("a mask value that does not occur changes nothing",
          np.array_equal(cat_surf.vol_bspline_sample(vol, grid, mask_value=0.0), out))
    check("align_corners=False samples elsewhere",
          not np.allclose(cat_surf.vol_bspline_sample(vol, grid, align_corners=False),
                          out))
    check("an empty grid gives an empty result",
          cat_surf.vol_bspline_sample(vol, np.zeros((0, 3), np.float32)).shape == (0,))

    for args, why in (((vol[0], grid), "a 2-D volume"),
                      ((vol, grid[..., :2]), "a grid without three coordinates")):
        try:
            cat_surf.vol_bspline_sample(*args)
            raised = False
        except ValueError:
            raised = True
        check(f"{why} is a ValueError", raised)


def test_vol_shoot_affine():
    section("Geodesic shooting")

    shape = (21, 23, 19)
    x, y, z = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in shape),
                          indexing="ij")
    gm = np.exp(-((x - 7.2) ** 2 / 24 + (y - 11.1) ** 2 / 31 +
                  (z - 8.4) ** 2 / 20)).astype(np.float32)
    wm = np.exp(-((x - 11.3) ** 2 / 19 + (y - 10.2) ** 2 / 26 +
                  (z - 9.1) ** 2 / 23)).astype(np.float32)
    extra = np.full(shape, 17.0, np.float32)
    template = np.stack((gm, wm, extra), axis=-1)
    templates = [template.copy() for _ in range(5)]
    mat = np.diag([1.1, 1.2, 1.3, 1.0])
    mat[:3, 3] = -0.5 * (np.asarray(shape) - 1) * np.diag(mat)[:3]

    result_c = cat_surf.vol_shoot(gm, wm, templates, mat, mat, nits=3,
                                  n_threads=1, inverse=True)
    result_f = cat_surf.vol_shoot(
        np.asfortranarray(gm), np.asfortranarray(wm),
        [np.asfortranarray(t) for t in templates], mat, mat, nits=3,
        n_threads=1, inverse=True)

    interior = np.s_[2:-2, 2:-2, 2:-2]
    check("forward and inverse deformation shapes",
          result_c["y"].shape == shape + (3,) and
          result_c["iy"].shape == shape + (3,))
    check("Jacobian and forward field are finite",
          result_c["jac"].shape == shape and
          np.isfinite(result_c["y"]).all() and
          np.isfinite(result_c["jac"]).all())
    check("inverse field is finite in the interior",
          np.isfinite(result_c["iy"][interior]).all())
    check("C- and Fortran-ordered inputs agree",
          np.array_equal(result_c["y"], result_f["y"]) and
          np.allclose(result_c["iy"], result_f["iy"], equal_nan=True) and
          np.array_equal(result_c["jac"], result_f["jac"]))

    grid = np.stack(np.meshgrid(*(np.arange(n, dtype=np.float32)
                                  for n in shape), indexing="ij"), axis=-1)
    forward_error = np.linalg.norm(result_c["y"] - grid, axis=-1)
    inverse_error = np.linalg.norm(result_c["iy"] - grid, axis=-1)
    check("asymmetric identity maps preserve voxel coordinates",
          np.max(forward_error[interior]) < 1.0 and
          np.max(inverse_error[interior]) < 1.0)


# ---------------------------------------------------------------------------
# Head-motion correction: known shifts of an analytic phantom are recovered,
# the reference volume is the identity, and mcflirt's outputs have their
# shapes.  The phantom is a sum of Gaussian blobs without symmetry.
# ---------------------------------------------------------------------------
_BLOBS = ((0.0, 0.0, 0.0, 12.0, 60.0), (-10.0, 7.0, 3.0, 4.5, 80.0),
          (8.0, -5.0, 8.0, 3.5, -50.0), (5.0, 12.0, -7.0, 5.0, 70.0),
          (-8.0, -10.0, -9.0, 3.0, 90.0))


def _phantom(shape, voxel, shift):
    """Blob phantom on a grid centred on the origin, moved by shift (mm)."""
    axes = [(np.arange(n) - 0.5 * (n - 1)) * voxel for n in shape]
    x, y, z = np.meshgrid(*axes, indexing="ij")
    v = np.full(shape, 10.0)
    for bx, by, bz, s, a in _BLOBS:
        d2 = ((x - shift[0] - bx) ** 2 + (y - shift[1] - by) ** 2 +
              (z - shift[2] - bz) ** 2)
        v += a * np.exp(-0.5 * d2 / (s * s))
    return v


def test_vol_realign():
    section("Head-motion correction (mcflirt replacement)")

    shape, voxel = (30, 32, 28), 2.0
    affine = np.diag([voxel, voxel, voxel, 1.0])
    affine[:3, 3] = [-0.5 * (n - 1) * voxel for n in shape]
    shifts = np.array([[0.0, 0.0, 0.0], [0.6, -0.4, 0.3], [1.1, -0.2, 0.7],
                       [1.5, 0.3, 1.0]])
    rng = np.random.default_rng(0)
    series = np.stack([_phantom(shape, voxel, d) + rng.normal(0.0, 0.5, shape)
                       for d in shifts], axis=-1).astype(np.float32)

    res = cat_surf.vol_realign(series, affine, refvol=0)
    est = -res["ras"][:, :3, 3]          # volume -> reference undoes the shift
    check("volume 0 is the reference", res["ref_index"] == 0)
    check("the reference matrix is exactly the identity",
          np.array_equal(res["fsl"][0], np.eye(4)))
    check("shifts are recovered within 0.1 mm",
          np.abs(est - shifts).max() < 0.1, f"{np.abs(est - shifts).max():.3f}")
    check("mcflirt's outputs have their shapes",
          res["par"].shape == (4, 6) and res["rms_abs"].shape == (4,)
          and res["rms_rel"].shape == (3,) and res["realigned"].shape == shape + (4,))
    check("the mean RMS files hold the means",
          abs(res["rms_abs_mean"] - res["rms_abs"].mean()) < 1e-12
          and abs(res["rms_rel_mean"] - res["rms_rel"].mean()) < 1e-12)

    bright = (1.25 * _phantom(shape, voxel, (0.0, 0.0, 0.0))).astype(np.float32)
    res = cat_surf.vol_realign(series, affine, ref=bright, resample=False)
    est = -res["ras"][:, :3, 3]
    check("a brighter separate reference: the intensity scale is its gain",
          np.abs(res["scale"] - 1.25).max() < 0.02, f"{res['scale']}")
    check("a brighter separate reference: shifts within 0.1 mm",
          np.abs(est - shifts).max() < 0.1, f"{np.abs(est - shifts).max():.3f}")
    check("resample=False returns no series", "realigned" not in res)


# ---------------------------------------------------------------------------
# Geodesic shooting: identical asymmetric maps on an oblique world grid give
# identity deformations in C- and Fortran-order inputs.
# ---------------------------------------------------------------------------
def test_vol_shoot():
    section("Geodesic shooting")

    shape = (16, 17, 15)
    x, y, z = np.meshgrid(*(np.arange(n, dtype=np.float32) for n in shape),
                          indexing="ij")
    gm = (0.55 * np.exp(-((x - 5) ** 2 / 18 + (y - 8) ** 2 / 25 +
                          (z - 6) ** 2 / 14)) +
          0.25 * np.exp(-((x - 11) ** 2 / 8 + (y - 4) ** 2 / 12 +
                          (z - 10) ** 2 / 7))).astype(np.float32)
    wm = (0.75 * np.exp(-((x - 8) ** 2 / 20 + (y - 10) ** 2 / 17 +
                          (z - 7) ** 2 / 13))).astype(np.float32)
    extra = np.full(shape, 100.0, np.float32)
    template = np.stack((gm, wm, extra), axis=-1)

    mat = np.diag([1.5, 1.5, 1.5, 1.0])
    mat[:3, 3] = [-11.25, -12.0, -10.5]
    affine = np.eye(4)
    affine[:3, 3] = [3.0, -1.5, 4.5]
    template_mat = affine @ mat
    grid = np.stack(np.meshgrid(*(np.arange(n, dtype=np.float32)
                                  for n in shape), indexing="ij"), axis=-1)

    results = []
    for order in ("C", "F"):
        arrays = [np.array(template, order=order) for _ in range(5)]
        results.append(cat_surf.vol_shoot(
            np.array(gm, order=order), np.array(wm, order=order), arrays,
            mat, template_mat, affine=affine, nits=3, n_threads=1,
            inverse=True,
        ))

    for result in results:
        inverse = result["iy"][2:-2, 2:-2, 2:-2]
        inverse_grid = grid[2:-2, 2:-2, 2:-2]
        check("forward field has template-grid shape",
              result["y"].shape == shape + (3,))
        check("inverse field has input-grid shape",
              result["iy"].shape == shape + (3,))
        check("Jacobian has template-grid shape", result["jac"].shape == shape)
        check("forward field and Jacobian are finite",
              np.isfinite(result["y"]).all() and np.isfinite(result["jac"]).all())
        check("input-to-template affine maps the identity fixture correctly",
              np.abs(result["y"][2:-2, 2:-2, 2:-2] -
                     grid[2:-2, 2:-2, 2:-2]).max() < 0.5)
        check("inverse field maps interior voxels back to identity",
              np.isfinite(inverse).all() and
              np.abs(inverse - inverse_grid).max() < 0.1)
    check("C- and Fortran-order inputs give identical fields",
          np.array_equal(results[0]["y"], results[1]["y"], equal_nan=True) and
          np.array_equal(results[0]["iy"], results[1]["iy"], equal_nan=True))

    for bad in (dict(nits=1), dict(nits=2), dict(lowres=0.0)):
        try:
            cat_surf.vol_shoot(gm, wm, [template] * 5, mat, template_mat,
                               affine=affine, n_threads=1, **bad)
            check(f"{bad} is rejected", False)
        except ValueError:
            check(f"{bad} is rejected", True)


# ---------------------------------------------------------------------------
# Unified segmentation: a head of concentric shells with one intensity per
# class, a bias field and noise, against templates that are its smoothed
# class maps.  The array API and the file-based mirror must agree, and every
# keyword left at None must be the default of CAT_UnifiedSegOptionsInit().
# ---------------------------------------------------------------------------
def _useg_phantom():
    shape = (37, 43, 37)
    vox = 5.0
    mat = np.diag([vox, vox, vox, 1.0])
    mat[:3, 3] = -0.5 * vox * (np.asarray(shape) - 1)
    x, y, z = (vox * (np.arange(n, dtype=np.float64) - 0.5 * (n - 1))
               for n in shape)
    x, y, z = np.meshgrid(x, y, z, indexing="ij")
    r = 67.0 * np.sqrt((x / 67.0) ** 2 + (y / 80.0) ** 2 + (z / 67.0) ** 2)
    fold = 4.0 * np.sin(0.13 * x) * np.cos(0.11 * y)
    inside = [0.5 * (1.0 - np.tanh((r - b) / 2.4))
              for b in (25.0 + fold, 38.0, 46.0, 55.0, 65.0)]
    cls = np.stack([np.clip(inside[1] - inside[0], 0, 1), inside[0],
                    np.clip(inside[2] - inside[1], 0, 1),
                    np.clip(inside[3] - inside[2], 0, 1),
                    np.clip(inside[4] - inside[3], 0, 1), 1.0 - inside[4]],
                   axis=-1).astype(np.float32)
    mu = np.array([65.0, 100.0, 30.0, 12.0, 140.0, 3.0])
    rng = np.random.default_rng(3)
    image = (cls @ mu) * np.exp(0.2 * np.sin(x / 45.0) + 0.15 * np.cos(y / 50.0))
    image = np.maximum(image + rng.normal(0.0, 2.0, shape), 0.2).astype(np.float32)

    def smooth(a, n):
        for _ in range(n):
            for ax in range(3):
                a = (np.roll(a, 1, ax) + a + np.roll(a, -1, ax)) / 3.0
        return a

    templates = [np.stack([smooth(cls[..., k], n) for k in range(6)],
                          axis=-1).astype(np.float32) for n in (3, 2, 1, 1, 0)]
    return image, templates, mat, np.argmax(cls, axis=-1)


def test_vol_unified_seg():
    section("Unified segmentation")

    image, templates, mat, truth = _useg_phantom()
    shape = image.shape
    kw = dict(ngaus=[1] * 6, lowres=8.0, samp=9.0, n_threads=2)

    d = cat_surf.vol_unified_seg_defaults()
    check("the defaults are those of the library",
          d["ngaus"] == [1, 1, 2, 3, 4, 2] and d["bias_model"] == "spline" and
          d["affreg"] == "mni" and d["noise"] == 0.0 and d["pve"] is True and
          d["sanlm"] is False and d["cleanup"] == 3 and d["pve_head"] is False and
          d["pve_gm_tol"] == 0.32 and d["biasfwhm"] == 45.0 and
          d["bias_levels"] == 2 and d["shoot_classes"] == 0,
          str({k: d.get(k) for k in ("cleanup", "shoot_classes")}))
    check("the affine registration is class-weighted on template 1, the grey "
          "matter level is voted, the image is denoised for the estimation "
          "and the segmentation, skull-stripping is detected, and the rest is "
          "off",
          d["affine_weight"] is True and d["tpl_affine"] == 1 and
          d["tpl_first"] == 0 and d["pve_gm_vote"] is True and
          d["pve_mrf"] == 0.0 and d["est_noise"] < 0 and d["box"] < 0 and
          d["ornlm"] is True and d["ornlm_strength"] == 0.5 and
          d["est_filtered"] is True and d["skullstripped"] == -1,
          str({k: d.get(k) for k in ("affine_weight", "tpl_affine", "tpl_first",
                                      "pve_gm_vote", "pve_mrf", "est_noise",
                                      "box", "ornlm")}))
    check("the deformation comes from CAT's shooting of the label map, with "
          "CAT's setting, and the segmentation is not repeated",
          d["deform"] is True and d["deform_regstr"] == 0.5 and
          d["deform_reg_scale"] == 1.0 and d["resegment"] is False,
          str({k: d.get(k) for k in ("deform", "deform_regstr",
                                      "deform_reg_scale", "resegment")}))
    check("the shooting keeps a step only if it improves the fit",
          d["step_control"] is True, str(d.get("step_control")))

    res = cat_surf.vol_unified_seg(image, templates, mat, mat, fractions=True,
                                   bias=True, deformation=True, inverse=True,
                                   **kw)
    prob = res["prob"]
    hard = np.argmax(prob, axis=-1)

    def dice(k):
        return 2.0 * ((hard == k) & (truth == k)).sum() / \
            ((hard == k).sum() + (truth == k).sum())

    check("the shooting reports the steps it halved and undid",
          all(isinstance(res["params"]["shooting"].get(k), int)
              for k in ("step_halvings", "steps_reverted")),
          str(res["params"]["shooting"]))
    check("class maps are uint8 on the image grid",
          prob.shape == shape + (6,) and prob.dtype == np.uint8)
    check("the posteriors sum to one",
          np.abs(prob.sum(axis=-1).astype(int) - 255).max() <= 3)
    check("grey and white matter are recovered",
          dice(0) > 0.9 and dice(1) > 0.9, f"GM {dice(0):.3f} WM {dice(1):.3f}")
    check("label, fractions, corrected image and bias field have the image grid",
          res["label"].shape == shape and res["fractions"].shape == shape + (6,) and
          res["corrected"].shape == shape and res["bias"].shape == shape)
    check("the fractions of the six classes sum to one",
          np.abs(res["fractions"].sum(axis=-1).astype(int) - 255).max() <= 4)
    check("by default the fractions of bone, soft tissue and air are their "
          "posteriors",
          not res["params"]["pve_head_done"] and
          np.abs(res["fractions"][..., 3:].astype(int) -
                 res["prob"][..., 3:].astype(int)).max() <= 1)
    check("the volumes from the fractions are reported",
          len(res["params"]["volume_pve_ml"]) == 6 and
          abs(sum(res["params"]["volume_pve_ml"]) - sum(res["params"]["volume_ml"])) <
          0.01 * sum(res["params"]["volume_ml"]))
    check("the label is 3 in white matter and 0 in air",
          abs(float(res["label"][truth == 1].mean()) - 3.0) < 0.15 and
          float(res["label"][truth == 5].mean()) < 0.05)
    check("the corrected image is the image times the bias field",
          np.allclose(res["corrected"], image * res["bias"], rtol=1e-5))
    check("deformation, Jacobian and inverse have their grids",
          res["y"].shape == shape + (3,) and res["jac"].shape == shape and
          res["iy"].shape == shape + (3,))
    lab = res["label"]
    gm = np.clip(np.where(lab <= 2, lab - 1, 3 - lab), 0, 1).astype(np.float32)
    wm = np.clip(lab - 2, 0, 1).astype(np.float32)
    ref = cat_surf.vol_shoot(gm, wm, [t[..., :2] for t in templates], mat, mat,
                             affine=res["params"]["affine"], regstr=0.5,
                             reg_scale=1.0, n_threads=2)
    check("by default the deformation is CAT_VolShoot of the label map's GM "
          "and WM",
          res["params"]["deformation"]["from_label"] and
          np.array_equal(res["y"], ref["y"]) and np.array_equal(res["jac"], ref["jac"]))
    res_k = cat_surf.vol_unified_seg(image, templates, mat, mat, deform=False,
                                     corrected=False, deformation=True, **kw)
    check("deform=False keeps the segmentation and returns the coupled "
          "deformation",
          not res_k["params"]["deformation"]["from_label"] and
          np.array_equal(res_k["prob"], res["prob"]) and
          np.array_equal(res_k["label"], res["label"]) and
          not np.array_equal(res_k["y"], res["y"]))
    res_r = cat_surf.vol_unified_seg(image, templates, mat, mat, resegment=True,
                                     deform_templates=[t[..., :3] for t in templates],
                                     corrected=False, **kw)
    hr = np.argmax(res_r["prob"], axis=-1)
    check("resegment with given deformation templates segments again",
          res_r["params"]["deformation"]["from_label"] and
          2.0 * ((hr == 1) & (truth == 1)).sum() / ((hr == 1).sum() + (truth == 1).sum()) > 0.9)
    p = res["params"]
    check("the parameters hold one Gaussian per class",
          len(p["mn"]) == 6 and p["lkp"] == list(range(6)) and
          p["affine"].shape == (4, 4) and p["bias_coef"].ndim == 3)
    check("the means of the tissues are ordered as in the phantom",
          p["mn"][2] < p["mn"][0] < p["mn"][1])
    # the spatial check alone, without the vote of the three estimates
    res_t = cat_surf.vol_unified_seg(image, templates, mat, mat,
                                     pve_gm_vote=False, corrected=False, **kw)
    pt = res_t["params"]
    check("pure grey matter is estimated from where it lies too, and agrees",
          pt["pve_gm_volume_ml"] >= 10 and not pt["pve_gm_corrected"] and
          not pt["pve_gm_voted"] and pt["pve_gm_hist"] == 0.0 and
          pt["pve_gm_fit"] == pt["pve_mean"][1] and
          abs(pt["pve_gm_spatial"] - pt["pve_gm_fit"]) <
          0.1 * (pt["pve_mean"][2] - pt["pve_mean"][0]),
          f"model {pt['pve_gm_fit']:.1f}, estimate {pt['pve_gm_spatial']:.1f}")
    res_g = cat_surf.vol_unified_seg(image, templates, mat, mat,
                                     pve_gm_tol=-1, corrected=False, **kw)
    check("without that check the result is the same and no estimate is reported",
          res_g["params"]["pve_gm_spatial"] == 0.0 and
          np.array_equal(res_g["label"], res_t["label"]) and
          np.array_equal(res_g["prob"], prob))

    res_f = cat_surf.vol_unified_seg(
        np.asfortranarray(image), [np.asfortranarray(t) for t in templates],
        mat, mat, label=False, corrected=False, **kw)
    check("C- and Fortran-order inputs give identical class maps",
          np.array_equal(prob, res_f["prob"]))
    res_d = cat_surf.vol_unified_seg(image, templates, mat, mat,
                                     bias_model="dct", noise=0.05, **kw)
    check("the DCT bias field and added noise run",
          res_d["params"]["bias_model"] == "dct" and
          res_d["params"]["noise_added"] > 0)
    res_b = cat_surf.vol_unified_seg(image, templates, mat, mat, bias_levels=0,
                                     corrected=False, **kw)
    check("the direct bias field has the spline the coarse-to-fine one ends with",
          res_b["params"]["bias_coef"].shape == pt["bias_coef"].shape and
          not np.array_equal(res_b["params"]["bias_coef"], pt["bias_coef"]))
    res_c = cat_surf.vol_unified_seg(image, templates, mat, mat, cleanup=0,
                                     pve_head=True, mrf=1.0, fractions=True,
                                     label=False, corrected=False, **kw)
    check("without the cleanup, with the MRF and with the head model it runs",
          res_c["params"]["pve_head_done"] and
          np.abs(res_c["fractions"].sum(axis=-1).astype(int) - 255).max() <= 4)

    res_o = cat_surf.vol_unified_seg(image, templates, mat, mat,
                                     affine_weight=False, tpl_affine=0,
                                     tpl_first=1, est_noise=0.04, box=0.0,
                                     pve_mrf=0.5, pve_gm_vote=False,
                                     prob=False, corrected=False, **kw)
    po = res_o["params"]
    check("the options of the affine registration, the estimation and the "
          "partial volume model are passed on",
          po["est_noise_sd"] > 0 and po["est_noise_type"] in ("rician", "gaussian") and
          po["pve_mrf_weight"] == 0.5 and po["pve_gm_hist"] == 0.0 and
          res_o["label"].shape == shape,
          f"noise {po['est_noise_sd']:.2f} ({po['est_noise_type']}), "
          f"MRF weight {po['pve_mrf_weight']}")
    check("the vote reports the histogram estimate of grey matter",
          res["params"]["pve_gm_hist"] > 0 and
          min(res["params"]["pve_gm_fit"], res["params"]["pve_gm_hist"],
              res["params"]["pve_gm_spatial"]) <= res["params"]["pve_mean"][1] <=
          max(res["params"]["pve_gm_fit"], res["params"]["pve_gm_hist"],
              res["params"]["pve_gm_spatial"]))
    # the cleanup level and the classes of the last shooting level act
    res_1 = cat_surf.vol_unified_seg(image, templates, mat, mat, cleanup=1,
                                     prob=False, corrected=False, **kw)
    res_3 = cat_surf.vol_unified_seg(image, templates, mat, mat, cleanup=3,
                                     prob=False, corrected=False, **kw)
    check("cleanup level 3 is the default and differs from level 1",
          np.array_equal(res_3["label"], res["label"]) and
          not np.array_equal(res_1["label"], res["label"]))
    res_m = cat_surf.vol_unified_seg(image, templates, mat, mat,
                                     shoot_classes=2, prob=False,
                                     corrected=False, **kw)
    res_n = cat_surf.vol_unified_seg(image, templates, mat, mat,
                                     shoot_classes=6, prob=False,
                                     corrected=False, **kw)
    check("the last shooting level matches every class by default, and "
          "grey and white matter alone when asked to",
          np.array_equal(res_n["label"], res["label"]) and
          not np.array_equal(res_m["label"], res["label"]) and
          np.isfinite(res_m["label"]).all())
    check("the phantom with its head is not taken for skull-stripped",
          res["params"]["skullstripped"] is False and
          res["params"]["head_coverage"] > 0.9,
          f"coverage {res['params']['head_coverage']:.2f}")
    stripped = np.where(truth <= 2, image, 0).astype(np.float32)
    # Nothing in this sphere of a brain tells its size, so the registration
    # blows it up over the head of the templates (coverage 0.62) and the
    # detection, which decides on that registration, cannot see it: the mode
    # is given here, and the detection checked where the affine is fixed.
    res_s = cat_surf.vol_unified_seg(stripped, templates, mat, mat, prob=True,
                                     corrected=False, skullstripped=1,
                                     **dict(kw, samp=float(abs(mat[0, 0]))))
    ps = res_s["prob"].astype(int)
    inside = stripped != 0
    check("a skull-stripped phantom is segmented as one: brain where it holds "
          "data, none outside",
          res_s["params"]["skullstripped"] is True and
          (ps[..., :3].sum(-1)[inside] > 127).mean() > 0.99 and
          ps[..., :3].sum(-1)[(~inside) & (truth > 2)].max() == 0)
    res_d = cat_surf.vol_unified_seg(stripped, templates, mat, mat,
                                     affine=np.eye(4), affine_mode="fixed",
                                     prob=False, corrected=False,
                                     **dict(kw, samp=float(abs(mat[0, 0]))))
    check("registered where it belongs, it is recognised",
          res_d["params"]["skullstripped"] is True and
          0.0 <= res_d["params"]["head_coverage"] < 0.5,
          f"coverage {res_d['params']['head_coverage']:.2f}")
    # The filter finds no noise to estimate on the coarse phantom with its
    # head and leaves it alone; on its brain alone it filters, so the
    # options of the denoising are checked there.
    kws = dict(kw, samp=float(abs(mat[0, 0])), prob=False, corrected=False)
    pn = res_s["params"]
    check("the ORNLM filter runs by default where it finds noise, and the "
          "noise of the estimation follows it",
          res["params"]["ornlm"]["weight"] == 0.0 and
          res["params"]["est_noise_sd"] == 0.0 and
          0.0 < pn["ornlm"]["weight"] <= 1.0 and pn["est_noise_sd"] > 0,
          f"{pn['ornlm']}, noise {pn['est_noise_sd']:.2f}")
    res_f = cat_surf.vol_unified_seg(stripped, templates, mat, mat,
                                     ornlm=False, **kws)
    check("without the filter there is neither",
          res_f["params"]["ornlm"]["weight"] == 0.0 and
          res_f["params"]["est_noise_sd"] == 0.0 and
          not np.array_equal(res_f["label"], res_s["label"]) and
          np.isfinite(res_f["label"]).all())
    res_e = cat_surf.vol_unified_seg(stripped, templates, mat, mat,
                                     est_filtered=False, **kws)
    check("the parameters can come from the image as it came",
          res_e["params"]["ornlm"]["weight"] == pn["ornlm"]["weight"] and
          res_e["params"]["est_noise_sd"] == 0.0 and
          not np.array_equal(res_e["label"], res_s["label"]))
    res_h = cat_surf.vol_unified_seg(stripped, templates, mat, mat,
                                     ornlm_strength=1.0, **kws)
    check("the strength of the filter is passed on",
          res_h["params"]["ornlm"]["weight"] > pn["ornlm"]["weight"] and
          abs(res_h["params"]["ornlm"]["h"] - 2.0 * pn["ornlm"]["h"]) <
          1e-6 * pn["ornlm"]["h"])
    res_k = cat_surf.vol_unified_seg(stripped, templates, mat, mat,
                                     skullstripped=0, **kws)
    res_j = cat_surf.vol_unified_seg(stripped, templates, mat, mat,
                                     skullstripped=1, **kws)
    check("the skull-strip mode can be switched off",
          res_k["params"]["skullstripped"] is False and
          res_j["params"]["skullstripped"] is True and
          np.array_equal(res_j["label"], res_s["label"]) and
          not np.array_equal(res_k["label"], res_s["label"]))

    for bad, why in ((dict(ngaus=[1, 1, 1]), "three Gaussian counts"),
                     (dict(tpl_affine=7), "an affine template beyond the series"),
                     (dict(skullstripped=2), "an unknown skull-strip mode"),
                     (dict(bias_model="poly"), "an unknown bias model"),
                     (dict(cleanup=4), "cleanup level 4"),
                     (dict(biasfwhm=1.0), "a bias field finer than the sampling"),
                     (dict(bias_levels=5), "more refinements than shooting levels"),
                     (dict(shoot_classes=7), "seven classes for the shooting"),
                     (dict(affine_mode="fixed"), "a fixed matrix that is missing")):
        try:
            cat_surf.vol_unified_seg(image, templates, mat, mat, **dict(kw, **bad))
            raised = False
        except ValueError:
            raised = True
        check(f"{why} is a ValueError", raised)
    try:
        cat_surf.vol_unified_seg(np.zeros(shape, np.float32), templates, mat,
                                 mat, **kw)
        raised = False
    except RuntimeError:
        raised = True
    check("an image without data is a RuntimeError", raised)

    # the mirror of CAT_VolUnifiedSeg, with the files the binary writes
    with tempfile.TemporaryDirectory() as tmp:
        # a folder with the name of the series is none of it
        folder = os.path.join(tmp, "study_0_GS_6class")
        os.mkdir(folder)
        img_file = os.path.join(tmp, "image.nii")
        _write_nifti_nd(img_file, image, mat)
        tpl_files = [os.path.join(folder, f"Template_{k}_GS_6class.nii") for k in range(5)]
        for k, t in enumerate(templates):
            _write_nifti_nd(tpl_files[k], t, mat)
            # CAT's series beside it: other templates, so another deformation
            _write_nifti_nd(os.path.join(folder, f"Template_{k}_GS.nii"),
                            templates[max(k - 1, 0)][..., :2], mat)
        out = {n: os.path.join(tmp, n + ".nii") for n in
               ("prob", "label", "pve", "corrected", "y", "iy", "jac")}
        params_file = os.path.join(tmp, "seg8.json")
        cli.vol_unified_seg(
            img_file, tpl_files[0], prob_file=out["prob"], label_file=out["label"],
            pve_file=out["pve"], corrected_file=out["corrected"], y_file=out["y"],
            iy_file=out["iy"], jac_file=out["jac"], params_file=params_file, **kw)
        pf = _read_nifti(out["prob"])
        check("the mirror writes the class maps of the array API",
              np.array_equal(pf["data"], prob) and
              abs(pf["scaling"][0] - 1.0 / 255.0) < 1e-9)
        check("the mirror writes the label map of the array API",
              np.array_equal(_read_nifti(out["label"])["data"], res["label"]))
        gs = [templates[max(k - 1, 0)][..., :2] for k in range(5)]
        ref = cat_surf.vol_shoot(gm, wm, gs, mat, mat, affine=p["affine"],
                                 regstr=0.5, reg_scale=1.0, n_threads=2)
        y = _read_nifti(out["y"])["data"]
        check("the mirror writes the deformation in mm in SPM's layout, onto "
              "CAT's templates beside the six-class ones",
              y.shape == shape + (1, 3) and
              np.allclose(y[..., 0, :], ref["y"] * np.diag(mat)[:3] + mat[:3, 3], atol=1e-3) and
              not np.allclose(ref["y"], res["y"], atol=1e-3) and
              _read_nifti(out["iy"])["data"].shape == shape + (1, 3))
        with open(params_file, encoding="utf-8") as fp:
            js = json.load(fp)
        check("the mirror writes the parameters as -params does: classes from 1 on",
              js["tool"] == "CAT_VolUnifiedSeg" and js["lkp"] == [1, 2, 3, 4, 5, 6] and
              np.allclose(js["mn"], p["mn"], rtol=1e-8) and
              js["bias"]["dims"] == list(p["bias_coef"].shape) and
              js["pve"]["done"] is True and js["image"] == img_file and
              js["template"] == tpl_files[0])

        def refused(error, **options):
            return _raises(lambda: cli.vol_unified_seg(img_file, tpl_files, **options), error)

        check("the mirror needs an output, as the binary does", refused(ValueError))
        flipped = os.path.join(tmp, "flipped.nii")
        other = mat.copy()
        other[0] *= -1
        _write_nifti_nd(flipped, np.ones(shape, np.uint8), other)
        check("the mirror refuses a mask on another grid, as the binary does",
              refused(ValueError, label_file=out["label"], mask_file=flipped))
        check("the mirror tests its outputs before the work",
              refused(OSError, label_file=os.path.join(tmp, "missing", "l.nii")) and
              refused(OSError, params_file=os.path.join(tmp, "missing", "p.json")))

        # CAT_VolShoot checks its files in the same way
        names = {"gm": gm, "wm": wm}
        for n, v in names.items():
            names[n] = os.path.join(tmp, n + ".nii")
            _write_nifti_nd(names[n], v, mat)
        gs_first = os.path.join(folder, "Template_0_GS.nii")
        cli.vol_shoot(names["gm"], names["wm"], gs_first, y_file=out["y"],
                      affine=p["affine"], regstr=0.5, reg_scale=1.0, n_threads=2)
        check("the mirror of CAT_VolShoot writes the same deformation",
              np.allclose(_read_nifti(out["y"])["data"], y, atol=1e-3))
        check("... and refuses maps on another grid, and a missing folder",
              _raises(lambda: cli.vol_shoot(names["gm"], flipped, gs_first, y_file=out["y"]),
                      ValueError) and
              _raises(lambda: cli.vol_shoot(names["gm"], names["wm"], gs_first, y_file=out["y"],
                                            lesion_file=flipped), ValueError) and
              _raises(lambda: cli.vol_shoot(names["gm"], names["wm"], gs_first,
                                            y_file=os.path.join(tmp, "missing", "y.nii")),
                      OSError))


# ---------------------------------------------------------------------------
# Boundary-based registration: cat_surf.bbreg takes its defaults from
# CAT_BBRegOptionsInit(), as CAT_SurfBBReg does, so the two give the same
# transform.  They had drifted apart: wm_dist 0.5 against 2.0, a +-15 mm
# grid against +-4 mm, no smoothing against 5 and 2 mm.
# ---------------------------------------------------------------------------
def test_bbreg_defaults():
    section("BBR defaults")

    import inspect

    from cat_surf._bbreg import _bbreg_defaults

    lib = _bbreg_defaults()
    params = inspect.signature(cat_surf.bbreg).parameters
    check("every setting of CAT_BBRegOpts is a parameter of bbreg",
          set(lib) <= set(params), str(set(lib) - set(params)))
    differ = {name: (params[name].default, value) for name, value in lib.items()
              if name in params and params[name].default != value}
    check("bbreg's defaults are CAT_BBRegOptionsInit()'s", not differ, str(differ))

    detect = inspect.signature(cat_surf.bbreg_detect_contrast).parameters
    check("contrast detection samples where bbreg does",
          detect["wm_dist"].default == lib["wm_dist"] and
          detect["gm_dist"].default == lib["gm_dist"])


# ---------------------------------------------------------------------------
# The BBR cost needs the direction of the contrast (Greve & Fischl 2009).  It
# used to take either sign, which made invert_contrast a no-op.  Left at -1
# the direction is found by the registration: bbreg must hand -1 to the
# library and not decide at the start, where the answer is right only within
# about 3 mm of the solution.
# ---------------------------------------------------------------------------
def _write_nifti(path, data, affine):
    """Write a float32 3-D volume as a single-file NIfTI-1 (numpy only)."""
    import struct

    data = np.asarray(data, dtype="<f4")
    hdr = bytearray(348)
    struct.pack_into("<i", hdr, 0, 348)
    struct.pack_into("<8h", hdr, 40, 3, *data.shape, 1, 1, 1, 1)
    struct.pack_into("<hh", hdr, 70, 16, 32)                  # float32
    vox = np.sqrt((np.asarray(affine)[:3, :3] ** 2).sum(axis=0))
    struct.pack_into("<8f", hdr, 76, 1.0, *vox, 0.0, 0.0, 0.0, 0.0)
    struct.pack_into("<f", hdr, 108, 352.0)                   # vox_offset
    struct.pack_into("<f", hdr, 112, 1.0)                     # scl_slope
    hdr[123] = 2                                              # mm
    struct.pack_into("<hh", hdr, 252, 0, 1)                   # sform only
    for r in range(3):
        struct.pack_into("<4f", hdr, 280 + 16 * r, *np.asarray(affine)[r])
    hdr[344:348] = b"n+1\0"
    with open(path, "wb") as f:
        f.write(bytes(hdr) + b"\0\0\0\0" + data.tobytes(order="F"))


def test_bbreg_contrast_direction():
    section("BBR contrast direction")

    import tempfile

    # white surface: an ellipsoid with outward faces
    radii = np.array([42.0, 50.0, 36.0])
    v, f = _icosphere(4, 1.0)
    v = v * radii
    c = v[f]
    if np.einsum("ij,ij->i", c[:, 0], np.cross(c[:, 1], c[:, 2])).sum() < 0:
        f = f[:, ::-1].copy()
    surf = (np.ascontiguousarray(v, dtype=np.float64),
            np.ascontiguousarray(f, dtype=np.int32))

    # BOLD-like image of it, moved: white matter 6% darker than grey matter
    shape, voxel, shift = (48, 56, 44), 2.5, np.array([3.0, -2.5, 2.0])
    affine = np.diag([voxel, voxel, voxel, 1.0])
    affine[:3, 3] = [-0.5 * (n - 1) * voxel for n in shape]
    axes = [(np.arange(n) - 0.5 * (n - 1)) * voxel for n in shape]
    x, y, z = np.meshgrid(*axes, indexing="ij")
    # distance to the surface along the radius, negative inside
    rho = np.sqrt(((x - shift[0]) / radii[0]) ** 2 + ((y - shift[1]) / radii[1]) ** 2 +
                  ((z - shift[2]) / radii[2]) ** 2)
    rad = np.sqrt((x - shift[0]) ** 2 + (y - shift[1]) ** 2 + (z - shift[2]) ** 2)
    dist = rad * (1.0 - 1.0 / np.maximum(rho, 1e-6))
    rng = np.random.default_rng(0)
    bold = 94.0 + 6.0 / (1.0 + np.exp(-dist / 0.6)) + rng.normal(0.0, 0.5, shape)

    with tempfile.TemporaryDirectory() as tmp:
        vol = os.path.join(tmp, "bold.nii")
        _write_nifti(vol, bold, affine)
        kw = dict(lh_surface=surf, wm_dist=1.5, gm_dist=1.5, grid_steps=2)
        m_auto, c_auto = cat_surf.bbreg(vol, **kw)
        m_bold, c_bold = cat_surf.bbreg(vol, invert_contrast=1, **kw)
        m_t1, c_t1 = cat_surf.bbreg(vol, invert_contrast=0, **kw)
        try:
            cat_surf.bbreg(vol, lh_surface=(surf[0] + 1000.0, surf[1]))
            raised = False
        except ValueError:
            raised = True

    # the matrix maps moving to fixed points, so its translation undoes the shift
    err = [np.abs(m[:3, 3] + shift).max() for m in (m_auto, m_bold, m_t1)]
    check("the direction has an effect on the result",
          abs(c_bold - c_t1) > 0.1 and np.abs(m_bold - m_t1).max() > 0.1,
          f"cost {c_bold:.3f} / {c_t1:.3f}")
    check("BOLD given as BOLD: shift recovered within 0.2 mm, cost well below 1",
          err[1] < 0.2 and c_bold < 0.5, f"{err[1]:.3f} mm, cost {c_bold:.3f}")
    check("BOLD given as T1: not recovered", err[2] > 1.0, f"{err[2]:.3f} mm")
    check("a surface outside the volume is an error, not a matrix", raised)
    check("direction left open: found, the result of BOLD given as BOLD",
          err[0] < 0.2 and np.abs(m_auto - m_bold)[:3, 3].max() < 0.1
          and abs(c_auto - c_bold) < 0.02,
          f"{err[0]:.3f} mm, cost {c_auto:.3f} / {c_bold:.3f}")


def test_bbreg_per_vertex_lengths():
    section("BBR takes one mask and thickness value per vertex")

    import tempfile

    v, f = _icosphere(3, 20.0)
    surf = (np.ascontiguousarray(v, dtype=np.float64),
            np.ascontiguousarray(f, dtype=np.int32))
    short = np.ones(len(v) - 1, dtype=np.float32)
    affine = np.diag([2.0, 2.0, 2.0, 1.0])
    affine[:3, 3] = -31.0
    with tempfile.TemporaryDirectory() as tmp:
        vol = os.path.join(tmp, "vol.nii")
        _write_nifti(vol, np.random.default_rng(0).random((32, 32, 32)), affine)
        # the C code read on behind the end of a shorter array
        for h in ("lh", "rh"):
            for name, call, key in (
                    ("bbreg", cat_surf.bbreg, "mask"),
                    ("bbreg", cat_surf.bbreg, "thickness"),
                    ("bbreg_detect_contrast", cat_surf.bbreg_detect_contrast, "mask")):
                try:
                    call(vol, **{f"{h}_surface": surf, f"{h}_{key}": short})
                    raised = False
                except ValueError as exc:
                    raised = f"{h}_{key}" in str(exc)
                check(f"{name}: a short {h}_{key} is an error", raised)


# ---------------------------------------------------------------------------
# Equi-volume layers: between spheres of 14 mm (pial) and 6 mm (white) the
# middle layer lies at 11.25 mm for an area that changes linearly with the
# depth.  It came out at 8.76 mm, on the other side of the middle.
# ---------------------------------------------------------------------------
def test_vol2surf_equivolume():
    section("equi-volume sampling of vol2surf")

    v, f = _icosphere(4, 10.0)
    c = v[f]
    if np.einsum("ij,ij->i", c[:, 0], np.cross(c[:, 1], c[:, 2])).sum() < 0:
        f = f[:, ::-1].copy()
    n, voxel = 80, 0.5
    affine = np.diag([voxel, voxel, voxel, 1.0])
    affine[:3, 3] = -0.5 * (n - 1) * voxel
    ax = (np.arange(n) - 0.5 * (n - 1)) * voxel
    x, y, z = np.meshgrid(ax, ax, ax, indexing="ij")
    radius = np.sqrt(x ** 2 + y ** 2 + z ** 2)
    pial, white = 14.0 ** 2, 6.0 ** 2
    for at in (-0.5, -0.25, 0.0, 0.25, 0.5):
        values, _ = cat_surf.vol2surf((radius, affine), v, f,
                                      thickness=np.full(len(v), 8.0),
                                      grid_start=at, grid_end=at, grid_steps=1,
                                      map_func="avg", equivolume=True)
        depth = (np.sqrt((at + 0.5) * white ** 2 + (0.5 - at) * pial ** 2)
                 - pial) / (white - pial)
        expected = 14.0 - 8.0 * depth
        check(f"layer at {at:+.2f}", abs(values.mean() - expected) < 0.1,
              f"{values.mean():.2f} instead of {expected:.2f} mm")


# ---------------------------------------------------------------------------
# resample_annot writes what the extension says.  It used to write the binary
# FreeSurfer format whatever the name, so T1Prep's *.label.gii parcellations
# were annot files that no GIfTI reader could open.
# ---------------------------------------------------------------------------
def test_ornlm():
    section("vol_ornlm / vol_ornlm_adaptive: defaults, units, noise estimate")
    rng = np.random.default_rng(1)
    x, y, z = np.mgrid[:64, :64, :64]
    r = np.sqrt((x - 32) ** 2 + (y - 32) ** 2 + (z - 32) ** 2)
    truth = np.where(r < 16, 400.0, np.where(r < 22, 260.0, np.where(r < 27, 80.0, 0.0)))
    vol = np.hypot(truth + rng.normal(0, 20, truth.shape),
                   rng.normal(0, 20, truth.shape)).astype(np.float32)
    core = r < 11

    d = cat_surf.vol_ornlm_defaults()
    check("defaults come from the C library",
          d["strength"] == 0.5 and d["nsr_floor"] == 0.015 and d["clip"] == 0.01 and
          d["sigma"] == 0.0 and d["normalize"] is True and d["search"] == 3 and d["patch"] == 1,
          str(d))

    out, info = cat_surf.vol_ornlm_adaptive(vol, (1.0, 1.0, 1.0), return_info=True)
    out = np.asarray(out)
    check("the noise is estimated within 15%",
          info["estimated"] and abs(info["sigma"] / 20.0 - 1.0) < 0.15, str(info))
    check("h follows the noise", abs(info["h"] - 2 * d["strength"] * info["nsr"]) < 1e-12)
    check("the noise in the core is more than halved",
          out[core].std() < 0.5 * vol[core].std(),
          f"{vol[core].std():.2f} -> {out[core].std():.2f}")
    again = np.asarray(cat_surf.vol_ornlm_adaptive(vol, (1.0, 1.0, 1.0), nthreads=3))
    check("threads do not change the result", np.array_equal(out, again))
    same = np.asarray(cat_surf.vol_ornlm_adaptive(vol, (1.0, 1.0, 1.0), strength=0, clip=0))
    check("strength 0 without the clip returns the input", np.array_equal(same, vol))
    clipped = np.asarray(cat_surf.vol_ornlm_adaptive(vol, (1.0, 1.0, 1.0), strength=0))
    check("the clip limits the output to the 99.99 percentile",
          clipped.max() < vol.max() and (clipped != vol).mean() < 2e-4,
          f"max {vol.max():.1f} -> {clipped.max():.1f}")

    fixed = np.asarray(cat_surf.vol_ornlm(vol, 0.05))
    scaled = np.asarray(cat_surf.vol_ornlm(vol * 10, 0.05)) / 10
    check("h is a fraction of the maximum",
          np.abs(fixed - scaled).max() < 2e-3 * float(vol.max()),
          f"max |diff| {np.abs(fixed - scaled).max():.3g}")
    check("the fixed filter reduces the noise too", fixed[core].std() < 0.7 * vol[core].std())
    absolute = np.asarray(cat_surf.vol_ornlm(vol, 0.05 * float(vol.max()), normalize=False))
    check("normalize=False takes h in image units",
          np.abs(fixed - absolute).max() < 2e-3 * float(vol.max()),
          f"max |diff| {np.abs(fixed - absolute).max():.3g}")
    classic = np.asarray(cat_surf.vol_ornlm(vol, 0.05, classic=True))
    check("classic sets the dark background to 0, the default does not",
          (classic[vol > 0] == 0).mean() > 0.2 and (fixed[vol > 0] == 0).sum() == 0)
    smap = np.full(vol.shape, 0.02, np.float32)
    check("a constant sigma_map is the scalar sigma",
          np.array_equal(np.asarray(cat_surf.vol_ornlm(vol, 0.05, sigma=0.02)),
                         np.asarray(cat_surf.vol_ornlm(vol, 0.05, sigma_map=smap))))
    nanvol = vol.copy()
    nanvol[32, 32, 32] = np.nan
    check("nan_value replaces NaN",
          np.asarray(cat_surf.vol_ornlm(nanvol, 0.05, nan_value=-1.0))[32, 32, 32] == -1.0)
    try:
        cat_surf.vol_ornlm(vol, 0.05, sigma_map=smap, classic=True)
        ok = False
    except ValueError:
        ok = True
    check("sigma_map with classic is refused", ok)


def test_sanlm_repeatable():
    section("vol_sanlm: repeatable, and the noise model does not stick")
    rng = np.random.default_rng(0)
    x, y, z = np.mgrid[:48, :48, :48]
    vol = (100 + 40 * (np.sqrt((x - 24) ** 2 + (y - 24) ** 2 + (z - 24) ** 2) < 15)
           + rng.normal(0, 8, x.shape)).astype(np.float32)

    first = np.asarray(cat_surf.vol_sanlm(vol.copy()))
    again = np.asarray(cat_surf.vol_sanlm(vol.copy()))
    check("two calls give the same result", np.array_equal(first, again),
          f"max |diff| {np.abs(first - again).max():.3g}")
    cat_surf.vol_sanlm(vol.copy(), is_rician=True)
    after = np.asarray(cat_surf.vol_sanlm(vol.copy()))
    check("a Rician call does not change later default calls",
          np.array_equal(first, after), f"max |diff| {np.abs(first - after).max():.3g}")


def test_missing_files_raise():
    section("a missing file raises instead of ending the interpreter")
    # The readers and writers used SAFE_FOPEN, which called exit(1): a missing
    # FreeSurfer surface or text file ended the whole Python process.
    for name, call in (
            ("read_surface of a FreeSurfer file",
             lambda: cat_surf.read_surface("/nonexistent/lh.white")),
            ("read_values of a text file",
             lambda: cat_surf.read_values("/nonexistent/values.txt")),
            ("write_values into a missing directory",
             lambda: cat_surf.write_values("/nonexistent_dir/values.txt", np.ones(3)))):
        try:
            call()
            check(f"{name} raises OSError", False, "returned normally")
        except OSError:
            check(f"{name} raises OSError", True)


def test_pbt_without_white_matter_raises():
    section("PBT without white matter raises instead of ending the interpreter")
    # one voxel passes the first check and is removed by the median filter
    g = np.indices((24, 24, 24)) - 12
    label = np.where((g ** 2).sum(0) < 64, 2.0, 1.0).astype(np.float32)
    label[12, 12, 12] = 3.0
    try:
        cat_surf.vol_thickness_pbt(label, (0.5, 0.5, 0.5))
        raised = False
    except RuntimeError:
        raised = True
    check("vol_thickness_pbt raises RuntimeError", raised)


def test_amap_rejects_bad_labels():
    section("vol_amap: out-of-range labels and empty classes are errors")
    x, y, z = np.mgrid[:32, :32, :32]
    r = np.sqrt((x - 16) ** 2 + (y - 16) ** 2 + (z - 16) ** 2)
    labels = np.where(r < 6, 3, np.where(r < 9, 2, np.where(r < 12, 1, 0))).astype(np.float32)
    t1 = (labels + np.random.default_rng(1).normal(0, 0.05, labels.shape)).astype(np.float32)

    prob, lab, mean = cat_surf.vol_amap(t1, labels)
    check("valid labels give finite class means", np.isfinite(mean).all(), str(mean))
    # halves round away from zero, as round() in CAT_VolAmap: 0.5 is CSF,
    # not background, and -0.5 is -1, not 0
    trial, t1_trial = labels.copy(), t1.copy()
    trial[1, 1, 1], t1_trial[1, 1, 1] = 0.5, 1.0
    lab = cat_surf.vol_amap(t1_trial, trial)[1]
    check("a label of 0.5 is CSF, not background", lab[1, 1, 1] != 0, str(lab[1, 1, 1]))
    for name, bad, kw in (("a label above the class count", 4, {}),
                          ("a negative label", -1, {}),
                          ("a label of -0.5", -0.5, {}),
                          ("a NaN label", np.nan, {}),
                          ("an unsupported class count", None, {"n_pure_classes": 7}),
                          ("a class without voxels", "no-csf", {})):
        trial = labels.copy()
        if bad == "no-csf":
            trial[trial == 1] = 2
        elif bad is not None:
            trial[16, 16, 16] = bad
        try:
            cat_surf.vol_amap(t1, trial, **kw)
            check(f"{name} is a ValueError", False)
        except ValueError:
            check(f"{name} is a ValueError", True)
    # Amap() checks its input itself now: a NaN in a labelled voxel used to
    # make the levels of its lattice windows NaN, no iteration ran the class
    # statistics of an empty lattice, and a voxel size of 0 divided by it
    t1_nan = t1.copy()
    t1_nan[16, 16, 16] = np.nan
    for name, call in (
            ("an intensity that is not finite in a labelled voxel",
             lambda: cat_surf.vol_amap(t1_nan, labels)),
            ("n_iters 0", lambda: cat_surf.vol_amap(t1, labels, n_iters=0)),
            ("a voxel size of 0",
             lambda: cat_surf.vol_amap(t1, labels, voxelsize=(1.0, 0.0, 1.0))),
            ("tissues of negative intensity",
             lambda: cat_surf.vol_amap(t1 - 5.0, labels))):
        check(f"{name} is a ValueError", _raises(call, ValueError))


def _write_annot(path, codes, table):
    """FreeSurfer .annot with a version-2 colour table of (name, r, g, b)."""
    import struct
    with open(path, "wb") as fh:
        fh.write(struct.pack(">i", len(codes)))
        for vno, code in enumerate(codes):
            fh.write(struct.pack(">ii", vno, int(code)))
        fh.write(struct.pack(">ii", 1, -2))          # colour table, version 2
        fh.write(struct.pack(">i", len(table)))
        fh.write(struct.pack(">i", 6) + b"smoke\0")
        fh.write(struct.pack(">i", len(table)))
        for i, (name, r, g, b) in enumerate(table):
            label = name.encode() + b"\0"
            fh.write(struct.pack(">ii", i, len(label)) + label)
            fh.write(struct.pack(">iiii", r, g, b, 0))


def test_resample_annot_formats():
    section("resample_annot: the output extension picks the format")
    src, src_f = _icosphere(3, 100.0)
    tgt, tgt_f = _icosphere(2, 100.0)
    table = [("north", 200, 30, 30), ("equator", 30, 200, 30), ("south", 30, 30, 200)]
    codes = np.array([r + 256 * g + 65536 * b for _, r, g, b in table])
    region = np.where(src[:, 2] > 30, 0, np.where(src[:, 2] < -30, 2, 1))

    with tempfile.TemporaryDirectory() as tmp:
        sph = os.path.join(tmp, "src.gii")
        tgt_sph = os.path.join(tmp, "tgt.gii")
        annot = os.path.join(tmp, "in.annot")
        cat_surf.write_surface(sph, src, src_f)
        cat_surf.write_surface(tgt_sph, tgt, tgt_f)
        _write_annot(annot, codes[region], table)

        out_gii = os.path.join(tmp, "out.label.gii")
        out_annot = os.path.join(tmp, "out.annot")
        out_txt = os.path.join(tmp, "out.txt")
        for out in (out_gii, out_annot, out_txt):
            cat_surf.resample_annot(sph, sph, tgt_sph, annot, out)

        with open(out_gii, "rb") as fh:
            check("a .gii output is GIfTI XML", fh.read(5) == b"<?xml")
        da = cat_surf.read_gifti_darrays(out_gii)[0]
        check("with NIFTI_INTENT_LABEL data", da["intent"] == 1002,
              str(da["intent_name"]))
        check("whose keys are the colour-table rows",
              da["min"] == 0 and da["max"] == len(table) - 1,
              f"{da['min']}..{da['max']}")
        with open(out_annot, "rb") as fh:
            check("an .annot output is still the FreeSurfer format",
                  int.from_bytes(fh.read(4), "big") == len(tgt))
        values = np.loadtxt(out_txt)
        check("anything else gets the annotation codes",
              set(np.unique(values).astype(int)) <= set(codes.tolist()))

        short = os.path.join(tmp, "short.annot")
        _write_annot(short, codes[region[:len(tgt)]], table)
        try:
            cat_surf.resample_annot(sph, sph, tgt_sph, short, out_gii)
            check("an annotation of the wrong length is a ValueError", False)
        except ValueError:
            check("an annotation of the wrong length is a ValueError", True)


# ---------------------------------------------------------------------------
# 6. Thickness QC tells a plate from a solid mass, which is the whole point:
#    a glued sulcus is recoverable, a subcortical mass is not, and thickness
#    alone cannot separate them.
# ---------------------------------------------------------------------------
def test_hull_and_normalized_area():
    section("sulcus_depth and get_area_normalized")
    v, f = _icosphere(3, 50.0)
    depth = cat_surf.sulcus_depth(v, f)
    check("a sphere lies on its own convex hull", np.abs(depth).max() < 0.1,
          f"max depth {np.abs(depth).max():.3g}")
    # it freed the address of a local pointer and aborted the interpreter
    area, total = cat_surf.get_area_normalized(v, f, v, f)
    check("get_area_normalized returns 4 pi r^2 for a sphere",
          abs(total / (4 * np.pi * 50.0 ** 2) - 1) < 0.01, f"{total:.1f}")
    check("and values that add up to it", abs(area.sum() / total - 1) < 1e-9)


# ---------------------------------------------------------------------------
# Local adaptive segmentation (CAT_Las.h) and the hemisphere partition
# (CAT_Partition.h), on the phantoms of tests/test_las.c and
# tests/test_partition.c.  The library is tested there; what is tested here is
# the way into it: that every array, voxel size, matrix and option arrives
# where it belongs.  So each function has a result that changes when two of
# its arguments are exchanged, and every option is read back from the C
# struct under the name of its keyword.
# ---------------------------------------------------------------------------
def _raises(call, *errors):
    """True if call() raises one of the errors."""
    try:
        call()
    except errors:
        return True
    except Exception as exc:
        print(f"       raised {type(exc).__name__}: {exc}")
        return False
    return False


def _las_phantom(bias=0.0, gm_gain=0.0, noise=0.0, seed=1):
    """
    The ball of tests/test_las.c, 72 x 72 x 60 voxels: white matter (400)
    inside a radius of 14 voxels, grey matter (300) to 20, CSF (100) to 25,
    every border one voxel wide.  A bias of +-bias along x, grey matter
    brighter by gm_gain of the way to white matter in the upper half along x,
    and Gaussian noise.  Returns the image and the label map.
    """
    shape = (72, 72, 60)
    x, y, z = np.meshgrid(*(np.arange(n) for n in shape), indexing="ij")
    r = np.sqrt((x - 36.0) ** 2 + (y - 36.0) ** 2 + (z - 30.0) ** 2)
    label = np.zeros(shape)
    for radius, top in ((25.0, 1.0), (20.0, 2.0), (14.0, 3.0)):
        label = np.where(r < radius + 0.5,
                         np.minimum(top, top - (r - (radius - 0.5))), label)
    gm = 300.0 + np.where(x >= 36, gm_gain * 100.0, 0.0)
    img = np.where(label >= 2.0, gm + (label - 2.0) * (400.0 - gm),
                   np.where(label >= 1.0, 100.0 + (label - 1.0) * (gm - 100.0),
                            label * 100.0))
    img = img * (1.0 + bias * (x - 36.0) / 36.0)
    if noise > 0.0:
        rng = np.random.default_rng(seed)
        img = img + np.where(label > 0.0, noise * rng.normal(size=shape), 0.0)
    return np.maximum(img, 0.0).astype(np.float32), label.astype(np.float32)


def _las_mean(out, label, tissue, side=-1):
    """Mean of out over the voxels labelled tissue: in the lower (0) or the
    upper (1) half along x, away from the plane between them, or all (-1)."""
    x = np.arange(label.shape[0])[:, None, None]
    hit = np.abs(label - tissue) <= 0.01
    if side >= 0:
        hit = hit & ((x >= 36) == bool(side)) & (np.abs(x - 36) >= 6)
    return float(out[hit].mean())


def _partition_phantom(vent=5.0, patch=False):
    """
    The phantom of tests/test_partition.c, 121 x 100 x 100 voxels: two
    hemispheres, the left one at low x -- balls of white matter (radius 15)
    in a shell of cortex (to 20), joined by a bar of white matter across the
    midline, each with a ventricle of CSF (radius vent, of which the atlas
    knows a radius of 2) and a thalamus of grey matter; below them a
    cerebellum and a brainstem.  With patch the left hemisphere has a ball
    of grey matter beside its ventricle that the atlas calls white matter and
    the guard atlas cortex.  Returns the label map, the atlas in aseg
    numbering and the guard atlas (100 / 101: cortex of the two sides).
    """
    shape = (121, 100, 100)
    x, y, z = np.meshgrid(*(np.arange(n, dtype=np.float64) for n in shape),
                          indexing="ij")

    def dist(cx, cy, cz):
        return np.sqrt((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2)

    label = np.ones(shape)
    aseg = np.zeros(shape, np.uint16)
    nmm = np.zeros(shape, np.uint16)
    for side in (0, 1):
        cx, vcx = (82.0, 78.0) if side else (38.0, 42.0)
        r = dist(cx, 50.0, 58.0)
        ball = np.where(r < 14.5, 3.0, np.where(r < 15.5, 3.0 - (r - 14.5),
                        np.where(r < 19.5, 2.0, 2.0 - (r - 19.5))))
        label = np.where(r < 20.5, ball, label)
        aseg[r < 20.0] = 42 if side else 3
        nmm[r < 20.0] = 100 + side
        aseg[r < 15.0] = 41 if side else 2
        nmm[r < 15.0] = 0
        r = dist(vcx, 50.0, 62.0)
        ramp = 1.0 + 2.0 * (r - (vent - 0.5))
        label = np.where(r < vent - 0.5, 1.0,
                         np.where((r < vent + 0.5) & (ramp < label), ramp, label))
        aseg[r < 2.0] = 43 if side else 4
        r = dist(cx, 50.0, 52.0)
        label = np.where(r < 4.0, 2.0, label)
        aseg[r < 4.0] = 49 if side else 10
    bar = (x >= 50) & (x <= 70) & (y >= 44) & (y <= 56) & (z >= 52) & (z <= 64)
    label = np.where(bar, 3.0, label)
    aseg[bar] = np.where(x <= 60, 2, 41)[bar]
    nmm[bar] = 0
    r = dist(60.0, 50.0, 22.0)                      # cerebellum
    label = np.where(r < 10.5, np.where(r < 6.0, 3.0,
                     np.where(r < 9.5, 2.0, 2.0 - (r - 9.5))), label)
    cerebellum = np.where(x < 60, np.where(r < 6.0, 7, 8),
                          np.where(r < 6.0, 46, 47))
    aseg[r < 10.0] = cerebellum[r < 10.0]
    r = dist(60.0, 50.0, 36.0)                      # brainstem
    label = np.where(r < 4.0, 3.0, label)
    aseg[r < 4.0] = 16
    if patch:
        r = dist(42.0, 58.0, 62.0)
        label = np.where(r < 3.0, 2.0, label)
        aseg[r < 3.0] = 2
        nmm[r < 3.0] = 100
    return label.astype(np.float32), aseg, nmm


_NIFTI_TYPES = {"u1": (2, 8), "i2": (4, 16), "f4": (16, 32), "u2": (512, 16)}


def _write_nifti_nd(path, data, affine, qform=False):
    """
    Write an array of up to five dimensions as a single-file NIfTI-1 in its
    own data type (numpy only).  The affine goes into the sform; with qform
    it goes into the qform alone, which this writer can do for a diagonal
    matrix whose x axis may be reversed.
    """
    import struct

    data = np.asarray(data)
    code, bits = _NIFTI_TYPES[data.dtype.str[1:]]
    affine = np.asarray(affine, dtype=np.float64)
    hdr = bytearray(348)
    struct.pack_into("<i", hdr, 0, 348)
    struct.pack_into("<8h", hdr, 40, data.ndim, *data.shape,
                     *([1] * (7 - data.ndim)))
    struct.pack_into("<hh", hdr, 70, code, bits)
    vox = np.sqrt((affine[:3, :3] ** 2).sum(axis=0))
    reversed_x = affine[0, 0] < 0.0
    struct.pack_into("<8f", hdr, 76, -1.0 if (qform and reversed_x) else 1.0,
                     *vox, 0.0, 0.0, 0.0, 0.0)
    struct.pack_into("<f", hdr, 108, 352.0)                   # vox_offset
    struct.pack_into("<f", hdr, 112, 1.0)                     # scl_slope
    hdr[123] = 2                                              # mm
    if qform:
        # x reversed: a half turn about y, with the z axis flipped by qfac
        struct.pack_into("<hh", hdr, 252, 1, 0)
        struct.pack_into("<6f", hdr, 256, 0.0, 1.0 if reversed_x else 0.0, 0.0,
                         *affine[:3, 3])
    else:
        struct.pack_into("<hh", hdr, 252, 0, 1)
        for r in range(3):
            struct.pack_into("<4f", hdr, 280 + 16 * r, *affine[r])
    hdr[344:348] = b"n+1\0"
    with open(path, "wb") as f:
        f.write(bytes(hdr) + b"\0\0\0\0" +
                data.astype(data.dtype.newbyteorder("<")).tobytes(order="F"))


def _read_nifti(path):
    """Voxels and header fields of a single-file NIfTI-1 (numpy only)."""
    import gzip
    import struct

    with (gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")) as f:
        raw = f.read()
    dim = struct.unpack_from("<8h", raw, 40)
    code = struct.unpack_from("<h", raw, 70)[0]
    dtype = {v[0]: "<" + k for k, v in _NIFTI_TYPES.items()}[code]
    shape = dim[1:1 + dim[0]]
    qform, sform = struct.unpack_from("<hh", raw, 252)
    return {
        "data": np.frombuffer(raw, dtype, int(np.prod(shape)),
                              int(struct.unpack_from("<f", raw, 108)[0])
                              ).reshape(shape, order="F"),
        "datatype": code,
        "pixdim": struct.unpack_from("<8f", raw, 76),
        "scaling": struct.unpack_from("<ff", raw, 112),
        "qform_code": qform,
        "sform_code": sform,
        "quatern": struct.unpack_from("<3f", raw, 256),
        "qoffset": np.array(struct.unpack_from("<3f", raw, 268), np.float32),
        "srow": np.array(struct.unpack_from("<12f", raw, 280),
                         np.float32).reshape(3, 4),
    }


def _nearest_labels(atlas, atlas_affine, affine, shape):
    """An atlas sampled at the voxel centres of another grid (nearest
    neighbour, 0 outside): the reference for the atlas-to-image functions."""
    ijk = np.stack(np.meshgrid(*(np.arange(n) for n in shape), indexing="ij"),
                   axis=-1).astype(np.float64)
    world = ijk @ np.asarray(affine)[:3, :3].T + np.asarray(affine)[:3, 3]
    inv = np.linalg.inv(atlas_affine)
    pos = np.floor(world @ inv[:3, :3].T + inv[:3, 3] + 0.5).astype(int)
    inside = np.all((pos >= 0) & (pos < np.array(atlas.shape)), axis=-1)
    pos = np.clip(pos, 0, np.array(atlas.shape) - 1)
    out = np.where(inside, atlas[pos[..., 0], pos[..., 1], pos[..., 2]], 0)
    return out.astype(atlas.dtype), world.astype(np.float32)


def _binary_options(tool):
    """
    The options of a tool from its argument table in Progs/ -- name to
    ParseArgv type -- and its static defaults, or None where the sources are
    not beside this file (an installed package).
    """
    import re

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                        "Progs", tool + ".c")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        src = f.read()
    options = dict(re.findall(r'\{"-([a-z0-9-]+)",\s*ARGV_([A-Z]+)', src))
    constants = {name: float(value) for name, value in
               re.findall(r"^static double (\w+) = ([-+0-9.eE]+);", src, re.M)}
    synopsis = re.search(r'synopsis\[\] = "([^"]*)"', src)
    return options, constants, synopsis.group(1) if synopsis else ""


def test_las_partition_defaults():
    section("vol_las / vol_partition: defaults and options cannot drift")

    import inspect

    from cat_surf._vol import _las_struct, _partition_struct

    las = cat_surf.vol_las_defaults()
    check("vol_las_defaults() holds the values of CAT_LasOptionsInit()",
          las == dict(peaks=[0.0, 0.0, 0.0], strength=1.0, fwhm_wm=8.0,
                      fwhm_gm=12.0, fwhm_csf=0.0, res=2.0, pure=0.25,
                      grad_wm=0.10, grad_gm=0.20, div_pct=85.0, support=100.0,
                      subcortical=0, sub_max=0.75, grad_hom=0.05,
                      hold_peaks=False, lasstr=1.0),
          str(las))
    part = cat_surf.vol_partition_defaults()
    check("vol_partition_defaults() holds the values of "
          "CAT_PartitionOptionsInit()",
          part == dict(atlas_margin=1.5, cortex_margin=2.0, side_open=1.5,
                       side_dilate=2.5, side_close=1.0, exclude_margin=0.5,
                       brainstem_reach=2.5, fill_reach=5.0, ventricle_reach=5.0,
                       keepout_margin=1.0, mask_close=0.5, mask_open=1.5,
                       mask_dilate=0.5, guard=True, border=3.0), str(part))

    # no default is written into a signature: every option is None there and
    # every default of the library has its keyword
    for fn, defaults, elsewhere in (
            (cat_surf.vol_las, las, {"lasstr": cat_surf.vol_las_simple}),
            (cat_surf.vol_partition, part,
             {"border": cat_surf.vol_partition_resample})):
        params = inspect.signature(fn).parameters
        missing = [k for k in defaults if k not in params and k not in elsewhere]
        fixed = [k for k in defaults if k in params and params[k].default is not None]
        check(f"every default is a keyword of {fn.__name__} that is None",
              not missing and not fixed, f"missing {missing}, not None {fixed}")
        for key, other in elsewhere.items():
            check(f"... and {key} one of {other.__name__}",
                  inspect.signature(other).parameters[key].default is None)
    check("vol_las_simple leaves its peaks to the library too",
          inspect.signature(cat_surf.vol_las_simple).parameters["peaks"].default
          is None)

    # every keyword arrives in the field of its name and in no other
    lib = {k: v for k, v in las.items() if k != "lasstr"}
    check("without keywords CAT_Las() gets its own defaults", _las_struct() == lib)
    wrong = []
    for i, key in enumerate(lib):
        value = {"peaks": [90.0, 310.0, 395.0], "subcortical": 2,
                 "strength": 0.5, "pure": 0.125, "sub_max": 0.5,
                 "hold_peaks": True}.get(key, 0.5 + i)
        if _las_struct(**{key: value}) != dict(lib, **{key: value}):
            wrong.append(key)
    check("every keyword of vol_las sets the field of its name, and only it",
          not wrong, str(wrong))
    lib = {k: v for k, v in part.items() if k != "border"}
    check("without keywords CAT_Partition() gets its own defaults",
          _partition_struct() == lib)
    wrong = []
    for i, key in enumerate(lib):
        value = (not lib[key]) if key == "guard" else 0.25 + 0.5 * i
        if _partition_struct(**{key: value}) != dict(lib, **{key: value}):
            wrong.append(key)
    check("every keyword of vol_partition sets the field of its name, and "
          "only it", not wrong, str(wrong))

    # the mirrors: one keyword per option of the binary, None by default
    for tool, fn, positional in (
            ("CAT_VolLas", cli.vol_las, ("t1_file", "label_file")),
            ("CAT_VolPartition", cli.vol_partition, ("label_file", "atlas_file"))):
        params = inspect.signature(fn).parameters
        check(f"cli.{fn.__name__}: the positional arguments are {positional}",
              tuple(params)[:len(positional)] == positional and
              all(params[p].default is inspect.Parameter.empty for p in positional),
              str(tuple(params)[:3]))
        fixed = [k for k, p in params.items() if k not in positional and
                 p.default not in (None, False)]
        check(f"cli.{fn.__name__}: no default of its own", not fixed, str(fixed))
        source = _binary_options(tool)
        if source is None:
            print(f"  skip Progs/{tool}.c is not here: its options are not "
                  "compared")
            continue
        options, constants, synopsis = source
        want = {name.replace("-", "_") + ("_file" if kind == "STRING" else "")
                for name, kind in options.items()}
        have = set(params) - set(positional)
        check(f"cli.{fn.__name__} has the options of {tool}, files as *_file",
              want == have, f"binary only {sorted(want - have)}, "
              f"mirror only {sorted(have - want)}")
        check(f"... and its positional arguments in the order of the synopsis",
              [w.split(".")[0] for w in synopsis.replace("<", " ").replace(">", " ").split()
               if w.split(".")[0] + "_file" in positional] ==
              [p[:-len("_file")] for p in positional], synopsis)
        if tool == "CAT_VolLas":
            check("-lasstr has the default vol_las_defaults() reports",
                  constants.get("lasstr") == las["lasstr"], str(constants))
        else:
            check("-border has the default vol_partition_defaults() reports, "
                  "and -vox is off",
                  constants.get("out_border") == part["border"] and
                  constants.get("out_vox") == 0.0, str(constants))


def test_vol_las():
    section("vol_las: local levels from a label map")
    vx = (1.5, 1.5, 1.5)
    S = cat_surf.LAS_SAMPLES
    check("LAS_SAMPLES are the values of CAT_Las.h",
          S == {"csf": 1, "gm": 2, "wm": 3, "region": 16}, str(S))

    # no noise, no local levels, the peaks given: the mapping alone
    img, label = _las_phantom()
    res = cat_surf.vol_las(img, label, vx, strength=0, peaks=(100, 300, 400))
    las = res["las"]
    check("only what was asked for is returned", sorted(res) == ["info", "las"],
          str(sorted(res)))
    check("strength 0 maps through the peaks alone: 3 x las is the label map",
          las.shape == img.shape and las.dtype == np.float32 and
          np.abs(3.0 * las - label).max() < 1e-4,
          f"max error {np.abs(3.0 * las - label).max():.3g}")
    check("the peaks are CSF, GM, WM, and those given are those in use",
          res["info"]["peaks"] == [100.0, 300.0, 400.0], str(res["info"]["peaks"]))
    check("peaks in another order are no T1 contrast",
          _raises(lambda: cat_surf.vol_las(img, label, vx, strength=0,
                                           peaks=(400, 300, 100)), RuntimeError))
    check("the image comes first, the label map second",
          _raises(lambda: cat_surf.vol_las(label, img, vx), RuntimeError, ValueError))
    only = cat_surf.vol_las(img, label, vx, las=False)
    check("las=False returns the estimate alone", sorted(only) == ["info"])

    # a bias of +-10% along x
    img, label = _las_phantom(bias=0.10, noise=3.0, seed=2)
    before = (img.copy(), label.copy())
    full = cat_surf.vol_las(img, label, vx, global_=True, fields=True, samples=True)
    las, fields = full["las"], full["fields"]
    check("the outputs asked for come with their shapes and types",
          sorted(full) == ["fields", "global", "info", "las", "samples"] and
          full["global"].shape == img.shape and full["global"].dtype == np.float32 and
          fields.shape == img.shape + (3,) and fields.dtype == np.float32 and
          full["samples"].shape == img.shape and full["samples"].dtype == np.uint8)
    check("the inputs are not changed",
          np.array_equal(img, before[0]) and np.array_equal(label, before[1]))
    flat = cat_surf.vol_las(img, label, vx, strength=0)["las"]
    lo, hi = _las_mean(flat, label, 3, 0), _las_mean(flat, label, 3, 1)
    check("without local levels the bias is in the result", hi - lo > 0.05,
          f"{lo:.3f} {hi:.3f}")
    lo, hi = _las_mean(las, label, 3, 0), _las_mean(las, label, 3, 1)
    check("white matter is 1 on both sides", abs(lo - 1) < 0.01 and abs(hi - 1) < 0.01,
          f"{lo:.4f} {hi:.4f}")
    lo, hi = _las_mean(las, label, 2, 0), _las_mean(las, label, 2, 1)
    check("grey matter is 2/3 on both sides",
          abs(lo - 2 / 3) < 0.015 and abs(hi - 2 / 3) < 0.015, f"{lo:.4f} {hi:.4f}")
    levels = [_las_mean(fields[..., 0], label, 1), _las_mean(fields[..., 1], label, 2),
              _las_mean(fields[..., 2], label, 3, 0), _las_mean(fields[..., 2], label, 3, 1)]
    check("the fields are the levels of CSF, GM and WM in that order, and the "
          "white matter level follows the bias",
          abs(levels[0] - 100) < 5 and abs(levels[1] - 300) < 5 and
          levels[2] < 395 and levels[3] > 405, str(np.round(levels, 1)))
    wide_wm = cat_surf.vol_las(img, label, vx, fwhm_wm=300)["las"]
    wide_gm = cat_surf.vol_las(img, label, vx, fwhm_gm=300)["las"]
    check("fwhm_wm is the kernel of the white matter level: too wide, the "
          "bias stays",
          _las_mean(wide_wm, label, 3, 1) - _las_mean(wide_wm, label, 3, 0) > 0.05)
    check("... and fwhm_gm is not",
          abs(_las_mean(wide_gm, label, 3, 0) - 1) < 0.01 and
          abs(_las_mean(wide_gm, label, 3, 1) - 1) < 0.01)
    again = cat_surf.vol_las(np.ascontiguousarray(img, dtype=np.float64),
                             np.ascontiguousarray(label), vx)["las"]
    check("C-ordered float64 input gives the same bits", np.array_equal(again, las))
    wide = np.zeros((144,) + img.shape[1:], np.float32)
    wide[::2] = img
    check("... and so does a strided view",
          np.array_equal(cat_surf.vol_las(wide[::2], label, vx)["las"], las))

    # the voxel sizes belong to the axes: turning the arrays with them gives
    # the same levels, turning the arrays alone does not
    sizes, turn, back = (1.0, 1.5, 2.0), (2, 0, 1), (1, 2, 0, 3)
    ref = cat_surf.vol_las(img, label, sizes, fields=True)["fields"]
    turned = [cat_surf.vol_las(img.transpose(turn), label.transpose(turn), v,
                               fields=True)["fields"].transpose(back)
              for v in (tuple(sizes[a] for a in turn), sizes)]
    with_sizes, without = (float(np.abs(t - ref).max()) for t in turned)
    check("voxelsize is one value per axis of the arrays",
          with_sizes < 0.05 and without > 1.0, f"{with_sizes:.3g} {without:.3g}")

    # grey matter 30% of the way to white matter in one half
    img, label = _las_phantom(gm_gain=0.3, noise=3.0, seed=3)
    res = cat_surf.vol_las(img, label, vx, global_=True, fields=True)
    lo, hi = _las_mean(res["global"], label, 2, 0), _las_mean(res["global"], label, 2, 1)
    check("global: the white matter level alone leaves a regional difference "
          "of grey matter", hi - lo > 0.05, f"{lo:.3f} {hi:.3f}")
    lo, hi = _las_mean(res["las"], label, 2, 0), _las_mean(res["las"], label, 2, 1)
    check("las: the grey matter level removes it",
          abs(lo - 2 / 3) < 0.015 and abs(hi - 2 / 3) < 0.015, f"{lo:.4f} {hi:.4f}")
    lo = _las_mean(res["fields"][..., 1], label, 2, 0)
    hi = _las_mean(res["fields"][..., 1], label, 2, 1)
    check("the grey matter level follows the tissue",
          abs(lo - 300) < 5 and abs(hi - 330) < 5, f"{lo:.1f} {hi:.1f}")
    wide_gm = cat_surf.vol_las(img, label, vx, fwhm_gm=300)["las"]
    wide_wm = cat_surf.vol_las(img, label, vx, fwhm_wm=300)["las"]
    check("fwhm_gm is the kernel of the grey matter level: too wide, the "
          "difference stays",
          _las_mean(wide_gm, label, 2, 1) - _las_mean(wide_gm, label, 2, 0) > 0.05)
    check("... and fwhm_wm is not",
          abs(_las_mean(wide_wm, label, 2, 0) - 2 / 3) < 0.015 and
          abs(_las_mean(wide_wm, label, 2, 1) - 2 / 3) < 0.015)

    # the samples
    img, label = _las_phantom(bias=0.05, gm_gain=0.2, noise=5.0, seed=4)

    def count(samples):
        return [int(((samples & 15) == S[t]).sum()) for t in ("csf", "gm", "wm")]

    def spread(samples):
        return max(float(np.abs(label[(samples & 15) == S[t]] - S[t]).max())
                   for t in ("csf", "gm", "wm"))

    base = cat_surf.vol_las(img, label, vx, samples=True)
    n = count(base["samples"])
    check("two runs give the same bits",
          np.array_equal(base["las"], cat_surf.vol_las(img, label, vx)["las"]))
    check("there are samples of every tissue, each with the label of its "
          "tissue within pure",
          min(n) > 1000 and spread(base["samples"]) <= 0.25 + 1e-6,
          f"{n} {spread(base['samples']):.3f}")
    narrow = cat_surf.vol_las(img, label, vx, pure=0.1, samples=True)["samples"]
    check("pure narrows that window", spread(narrow) <= 0.1 + 1e-6,
          f"{spread(narrow):.3f}")
    few = count(cat_surf.vol_las(img, label, vx, grad_wm=0.02, samples=True)["samples"])
    check("grad_wm limits the samples of white matter alone",
          few[2] < 0.9 * n[2] and few[:2] == n[:2], f"{n} -> {few}")
    few = count(cat_surf.vol_las(img, label, vx, grad_gm=0.04, samples=True)["samples"])
    check("grad_gm those of grey matter and CSF",
          few[0] < 0.9 * n[0] and few[1] < 0.9 * n[1] and few[2] == n[2],
          f"{n} -> {few}")
    few = count(cat_surf.vol_las(img, label, vx, div_pct=50, samples=True)["samples"])
    check("div_pct is a percentile: at 50 about half of the samples are left",
          all(0.3 * a < b < 0.7 * a for a, b in zip(n, few)), f"{n} -> {few}")

    # deep grey matter: a block the label map takes for a GM/WM mixture
    atlas = np.zeros(img.shape, np.uint8)
    atlas[30:36, 30:42, 24:36] = 9                  # thalamus, left and right
    atlas[36:42, 30:42, 24:36] = 10
    block = atlas > 0
    img, label = img.copy(), label.copy()
    img[block] -= 40.0
    label[block] = 2.6

    def region(**keywords):
        out = cat_surf.vol_las(img, label, vx, samples=True, **keywords)
        return (out["samples"] & S["region"]) > 0, out

    off, out0 = region(atlas=atlas)
    check("subcortical 0 (the default) leaves deep grey matter alone",
          not off.any() and out0["info"]["region_ml"] == 0.0)
    by_atlas, out1 = region(atlas=atlas, subcortical=1)
    check("subcortical 1 takes the structures of the atlas for grey matter",
          by_atlas.sum() > 1000 and not (by_atlas & ~block).any() and
          out1["info"]["region_ml"] > 0.0 and
          out1["las"][block].mean() < out0["las"][block].mean() - 0.1,
          f"{int(by_atlas.sum())} voxels, las {out0['las'][block].mean():.3f} "
          f"-> {out1['las'][block].mean():.3f}")
    homogeneous, _ = region(subcortical=2)
    check("subcortical 2 finds them without an atlas", homogeneous.sum() > 500,
          str(int(homogeneous.sum())))
    check("sub_max and grad_hom limit what counts as such a region",
          region(subcortical=2, sub_max=0.5)[0].sum() < 0.5 * homogeneous.sum() and
          not region(subcortical=2, grad_hom=0.001)[0].any())

    # errors
    for name, call, errors in (
            ("a label map on another grid",
             lambda: cat_surf.vol_las(img, label[:-1], vx), (ValueError,)),
            ("two voxel sizes",
             lambda: cat_surf.vol_las(img, label, (1.5, 1.5)), (ValueError,)),
            ("a voxel size that is not finite",
             lambda: cat_surf.vol_las(img, label, (1.5, np.nan, 1.5)), (ValueError,)),
            ("an infinite voxel size",
             lambda: cat_surf.vol_las(img, label, (1.5, np.inf, 1.5)), (ValueError,)),
            ("a voxel size of 0",
             lambda: cat_surf.vol_las(img, label, (1.5, 0.0, 1.5)), (ValueError,)),
            ("a complex image",
             lambda: cat_surf.vol_las(img.astype(complex), label, vx), (TypeError,)),
            ("a 2-D image",
             lambda: cat_surf.vol_las(img[0], label[0], vx), (ValueError,)),
            ("pure 0", lambda: cat_surf.vol_las(img, label, vx, pure=0), (ValueError,)),
            ("strength 2",
             lambda: cat_surf.vol_las(img, label, vx, strength=2), (ValueError,)),
            ("an infinite kernel",
             lambda: cat_surf.vol_las(img, label, vx, fwhm_wm=np.inf), (ValueError,)),
            ("two peaks",
             lambda: cat_surf.vol_las(img, label, vx, peaks=(100, 300)), (ValueError,)),
            ("subcortical 3",
             lambda: cat_surf.vol_las(img, label, vx, subcortical=3), (ValueError,)),
            ("subcortical 1 without an atlas",
             lambda: cat_surf.vol_las(img, label, vx, subcortical=1), (ValueError,)),
            ("an atlas on another grid",
             lambda: cat_surf.vol_las(img, label, vx, atlas=atlas[:-1]), (ValueError,)),
            ("an atlas with labels above 255",
             lambda: cat_surf.vol_las(img, label, vx, atlas=atlas + np.uint16(300)),
             (ValueError,)),
            ("a label map without white matter",
             lambda: cat_surf.vol_las(img, np.minimum(label, 2), vx), (RuntimeError,))):
        check(f"{name} raises {errors[0].__name__}", _raises(call, *errors))


def test_vol_las_simple():
    section("vol_las_simple: the simplified LAS of CAT12")

    img, label = _las_phantom(bias=0.10, noise=3.0, seed=5)
    rounded = np.floor(label + 0.5)
    gm, wm, csf = rounded == 2, rounded == 3, rounded == 1
    res = cat_surf.vol_las_simple(img, gm, wm, csf, fields=True)
    las, fields = res["las"], res["fields"]
    check("las and fields come with their shapes and types",
          sorted(res) == ["fields", "las"] and las.shape == img.shape and
          las.dtype == np.float32 and fields.shape == img.shape + (3,) and
          fields.dtype == np.float32)
    lo, hi = _las_mean(las, label, 3, 0), _las_mean(las, label, 3, 1)
    check("white matter is 1 on both sides of a bias",
          abs(lo - 1) < 0.02 and abs(hi - 1) < 0.02, f"{lo:.4f} {hi:.4f}")
    lo, hi = _las_mean(las, label, 2, 0), _las_mean(las, label, 2, 1)
    check("grey matter is 2/3 on both sides",
          abs(lo - 2 / 3) < 0.03 and abs(hi - 2 / 3) < 0.03, f"{lo:.4f} {hi:.4f}")
    levels = [_las_mean(fields[..., 0], label, 1), _las_mean(fields[..., 1], label, 2),
              _las_mean(fields[..., 2], label, 3, 0), _las_mean(fields[..., 2], label, 3, 1)]
    check("the fields are those of the darkest, the middle and the brightest "
          "tissue, and the brightest follows the bias",
          abs(levels[0] - 100) < 5 and abs(levels[1] - 300) < 5 and
          levels[3] - levels[2] > 8, str(np.round(levels, 1)))

    # a peak belongs to the class of its name: peaks are CSF, GM, WM, the
    # classes GM, WM, CSF
    def tissues(out):
        return [_las_mean(out, label, t) for t in (1, 2, 3)]

    ref = tissues(las)
    double_wm = tissues(cat_surf.vol_las_simple(img, gm, wm, csf,
                                                peaks=(0, 0, 800))["las"])
    check("a white matter peak twice too high lowers white matter alone",
          0.6 < double_wm[2] < 0.85 and abs(double_wm[1] - ref[1]) < 0.03 and
          abs(double_wm[0] - ref[0]) < 0.03, str(np.round(double_wm, 3)))
    double_csf = tissues(cat_surf.vol_las_simple(img, gm, wm, csf,
                                                 peaks=(200, 0, 0))["las"])
    check("a CSF peak twice too high halves CSF alone",
          abs(double_csf[0] - 1 / 6) < 0.03 and abs(double_csf[1] - ref[1]) < 0.03 and
          abs(double_csf[2] - ref[2]) < 0.03, str(np.round(double_csf, 3)))

    default = cat_surf.vol_las_defaults()["lasstr"]
    check("lasstr is the default of CAT_VolLas when left out",
          np.array_equal(cat_surf.vol_las_simple(img, gm, wm, csf, lasstr=default)["las"],
                         las))
    check("... and smooths the fields below 1",
          not np.array_equal(cat_surf.vol_las_simple(img, gm, wm, csf, lasstr=0)["las"],
                             las))
    as_bytes = [np.where(c, 255, 0).astype(np.uint8) for c in (gm, wm, csf)]
    check("classes of 0..255 and boolean masks are the same",
          np.array_equal(cat_surf.vol_las_simple(img, *as_bytes)["las"], las))
    check("fields alone can be asked for",
          sorted(cat_surf.vol_las_simple(img, gm, wm, csf, las=False, fields=True))
          == ["fields"])

    hole = img.copy()
    hole[36, 36, 30] = np.nan
    for name, call, error in (
            ("an image with a NaN",
             lambda: cat_surf.vol_las_simple(hole, gm, wm, csf), ValueError),
            ("classes as probabilities",
             lambda: cat_surf.vol_las_simple(img, gm.astype(np.float32), wm, csf),
             TypeError),
            ("classes beyond 255",
             lambda: cat_surf.vol_las_simple(img, gm.astype(np.uint16) * 300, wm, csf),
             ValueError),
            ("a class on another grid",
             lambda: cat_surf.vol_las_simple(img, gm[:-1], wm, csf), ValueError),
            ("no output",
             lambda: cat_surf.vol_las_simple(img, gm, wm, csf, las=False), ValueError),
            ("two peaks",
             lambda: cat_surf.vol_las_simple(img, gm, wm, csf, peaks=(1, 2)), ValueError),
            ("a class without voxels",
             lambda: cat_surf.vol_las_simple(img, gm, np.zeros_like(wm), csf),
             RuntimeError)):
        check(f"{name} raises {error.__name__}", _raises(call, error))


def test_atlas_to_image():
    section("vol_las_atlas_to_image / vol_partition_atlas_to_image")

    # an atlas of 4 x 3 x 2 voxels of 2 mm with its first voxel at
    # (-10, 0, 0) mm, and five voxels of an image: at the first and the last
    # voxel of the atlas, between two, outside, and without a position
    world2vox = np.array([[0.5, 0, 0, 5.0], [0, 0.5, 0, 0], [0, 0, 0.5, 0],
                          [0, 0, 0, 1.0]])
    iy = np.array([[-10, 0, 0], [-4, 4, 2], [-7.9, 2.1, 0.4], [-12, 0, 0],
                   [np.nan, 0, 0]], np.float32).reshape(5, 1, 1, 3)
    for fn, dtype, first, top in (
            (cat_surf.vol_las_atlas_to_image, np.uint8, 1, 255),
            (cat_surf.vol_partition_atlas_to_image, np.uint16, 1000, 65535)):
        atlas = (first + np.arange(24)).astype(dtype).reshape((4, 3, 2), order="F")
        out = fn(atlas, iy, world2vox)
        want = [first, first + 23, int(atlas[1, 1, 0]), 0, 0]
        check(f"{fn.__name__}: nearest voxel, 0 outside and without a position",
              out.shape == (5, 1, 1) and out.dtype == dtype and
              out.ravel().tolist() == want, f"{out.ravel().tolist()} for {want}")
        check("... a vector image as nibabel reads it, (X, Y, Z, 1, 3), is the same",
              np.array_equal(fn(atlas, iy[:, :, :, None, :], world2vox), out))
        check("... and so is a C-ordered atlas of another integer type",
              np.array_equal(fn(np.ascontiguousarray(atlas, dtype=np.int32), iy,
                                world2vox), out))
        for name, call, error in (
                ("positions with two components",
                 lambda: fn(atlas, iy[..., :2], world2vox), ValueError),
                ("a 3 x 3 matrix", lambda: fn(atlas, iy, world2vox[:3, :3]), ValueError),
                ("a matrix that is not finite",
                 lambda: fn(atlas, iy, world2vox * np.nan), ValueError),
                ("a 2-D atlas", lambda: fn(atlas[0], iy, world2vox), ValueError),
                ("an atlas with a label that does not fit",
                 lambda: fn(atlas.astype(np.int64) + top, iy, world2vox), ValueError),
                ("an atlas with fractions",
                 lambda: fn(atlas + 0.5, iy, world2vox), ValueError)):
            check(f"... {name} raises {error.__name__}", _raises(call, error))


def test_vol_partition():
    section("vol_partition: the two hemisphere maps")
    R, P = cat_surf.PARTITION_ROLES, cat_surf.PARTITION_PARTS
    check("PARTITION_ROLES and PARTITION_PARTS are the values of CAT_Partition.h",
          R == dict(labelled=1, left=2, right=4, cortex=8, fill=16, ventricle=32,
                    keepout=64, exclude=128, brainstem=256, guard_cortex=512,
                    guard_mtl=1024) and
          P == dict(left=1, right=2, fill=4, ventricle=8, exclude=16, guard=32,
                    mask=64), f"{R} {P}")

    # the role tables
    codes = np.array([0, 2, 42, 4, 49, 8, 16, 24], np.uint16).reshape((2, 2, 2), order="F")
    roles = cat_surf.vol_partition_roles_aseg(codes)
    L = R["labelled"]
    check("aseg: sides, cortex, fills, cerebellum, brainstem, and a label "
          "without a role",
          roles.dtype == np.uint16 and roles.shape == codes.shape and
          roles.ravel(order="F").tolist() ==
          [0, L | R["left"], L | R["right"] | R["cortex"],
           L | R["left"] | R["fill"] | R["ventricle"], L | R["right"] | R["fill"],
           L | R["exclude"], L | R["brainstem"], L], str(roles.ravel(order="F")))
    guard_codes = np.array([0, 31, 47, 100, 207, 0, 0, 0], np.uint16).reshape(
        (2, 2, 2), order="F")
    guard = cat_surf.vol_partition_roles_nmm(guard_codes)
    check("Neuromorphometrics: medial temporal structures and cortical parcels",
          guard.ravel(order="F").tolist() ==
          [0, R["guard_mtl"], R["guard_mtl"], R["guard_cortex"], R["guard_cortex"],
           0, 0, 0], str(guard.ravel(order="F")))
    kept = roles.copy()
    both = cat_surf.vol_partition_roles_nmm(guard_codes, roles)
    check("the atlas comes first, the roles it adds to second, and they are "
          "not changed",
          np.array_equal(both, roles | guard) and np.array_equal(roles, kept))
    check("an atlas and roles on different grids raise ValueError",
          _raises(lambda: cat_surf.vol_partition_roles_nmm(guard_codes, roles[:1]),
                  ValueError))

    # the phantom
    vx = (0.5, 0.5, 0.5)
    label, aseg, nmm = _partition_phantom()
    roles = cat_surf.vol_partition_roles_aseg(aseg)
    res = cat_surf.vol_partition(label, roles, vx, parts=True)
    lh, rh, parts, info = res["lh"], res["rh"], res["parts"], res["info"]
    check("lh, rh and parts come with their shapes and types",
          sorted(res) == ["info", "lh", "parts", "rh"] and
          lh.shape == label.shape and lh.dtype == np.float32 and
          rh.shape == label.shape and rh.dtype == np.float32 and
          parts.shape == label.shape and parts.dtype == np.uint8)
    check("a map lies between 1 and 3 and is the label map, CSF or white matter",
          lh.min() >= 1 and lh.max() <= 3 and rh.min() >= 1 and rh.max() <= 3 and
          not ((lh != label) & (lh != 1) & (lh != 3)).any())
    check("white matter of a side is in its own map only",
          lh[30, 50, 60] == 3 and rh[30, 50, 60] == 1 and rh[90, 50, 60] == 3 and
          lh[90, 50, 60] == 1)
    check("cortex is kept in its own map only",
          lh[38, 67, 58] == 2 and rh[38, 67, 58] == 1 and rh[82, 67, 58] == 2 and
          lh[82, 67, 58] == 1)
    check("the ventricle is filled where the atlas has it and beyond, where "
          "only the label map has it",
          lh[42, 50, 62] == 3 and rh[78, 50, 62] == 3 and label[46, 50, 62] == 1 and
          lh[46, 50, 62] == 3 and rh[74, 50, 62] == 3)
    check("the thalamus is filled",
          label[38, 50, 52] == 2 and lh[38, 50, 52] == 3 and rh[82, 50, 52] == 3)
    check("cerebellum and brainstem are removed from both",
          lh[57, 50, 22] == 1 and rh[57, 50, 22] == 1 and lh[63, 50, 15] == 1 and
          rh[63, 50, 15] == 1 and lh[60, 50, 36] == 1 and rh[60, 50, 36] == 1)
    one_side = label.copy()
    one_side[61:] = 1.0
    check("a label map with one hemisphere only is a RuntimeError, not the "
          "atlas of the other side",
          _raises(lambda: cat_surf.vol_partition(one_side, roles, vx), RuntimeError))
    check("info: the white matter of each map is a ball (Euler number 2), "
          "both hold the same amount, and the fills are reported",
          info["euler"] == [2, 2] and info["wm_ml"][0] > 1.0 and
          abs(info["wm_ml"][0] - info["wm_ml"][1]) < 0.02 * info["wm_ml"][0] and
          info["fill_ml"] > 0.1 and info["ventricle_ml"] > 0.1 and
          info["fill_gm_ml"] > 0.05 and info["exclude_ml"] > 0.1, str(info))
    check("parts: sides, fills, what was removed, and the mask",
          parts[30, 50, 60] & P["left"] and not parts[30, 50, 60] & P["right"] and
          parts[90, 50, 60] & P["right"] and parts[46, 50, 62] & P["ventricle"] and
          parts[46, 50, 62] & P["fill"] and parts[38, 50, 52] & P["fill"] and
          not parts[30, 50, 60] & P["ventricle"] and parts[57, 50, 22] & P["exclude"] and
          not parts[30, 50, 60] & P["exclude"] and parts[30, 50, 60] & P["mask"] and
          not parts[0, 0, 0] & P["mask"])
    one = cat_surf.vol_partition(label, roles, vx, rh=False)
    check("one hemisphere alone is the same map",
          sorted(one) == ["info", "lh"] and np.array_equal(one["lh"], lh))
    again = cat_surf.vol_partition(np.ascontiguousarray(label, dtype=np.float64),
                                   np.ascontiguousarray(roles, dtype=np.int32),
                                   vx, lh=False)["rh"]
    check("C-ordered input of other types gives the same bits",
          np.array_equal(again, rh))
    check("the label map comes first, the roles second",
          _raises(lambda: cat_surf.vol_partition(roles, label, vx),
                  ValueError, TypeError))

    # a ventricle of radius 8 where the atlas has one of radius 2: lengths
    # are mm, and each reach is its own
    label8, aseg8, _ = _partition_phantom(vent=8.0)
    roles8 = cat_surf.vol_partition_roles_aseg(aseg8)
    far = (49, 50, 62)              # CSF 7 voxels from the centre of the ventricle

    def left(voxel, **keywords):
        return cat_surf.vol_partition(label8, roles8, (voxel,) * 3, rh=False,
                                      parts=True, **keywords)

    res = left(0.5)
    check("an enlarged ventricle is filled to its wall, and not into white matter",
          label8[far] == 1 and res["lh"][far] == 3 and res["info"]["euler"][0] == 2 and
          not res["parts"][30, 50, 50] & P["ventricle"])
    short = left(1.0)
    check("voxelsize counts the reach in mm: with voxels twice as large it "
          "falls short", short["lh"][far] == 1 and short["info"]["euler"][0] != 2)
    longer = left(1.0, ventricle_reach=10)
    check("ventricle_reach is that reach",
          longer["lh"][far] == 3 and longer["info"]["euler"][0] == 2 and
          longer["info"]["ventricle_ml"] > 1.5 * short["info"]["ventricle_ml"],
          str(longer["info"]))
    other = left(1.0, fill_reach=10)
    check("... and fill_reach is another: more is filled, but no more of "
          "the ventricle",
          other["info"]["ventricle_ml"] == short["info"]["ventricle_ml"] and
          other["info"]["fill_ml"] > 1.1 * short["info"]["fill_ml"] and
          other["info"]["euler"][0] != 2, str(other["info"]))

    # grey matter the atlas takes for white matter: filled, unless the guard
    # atlas locates it as cortex
    label, aseg, nmm = _partition_phantom(patch=True)
    plain = cat_surf.vol_partition_roles_aseg(aseg)
    guarded = cat_surf.vol_partition_roles_nmm(nmm, plain)
    c = (42, 58, 62)
    res = cat_surf.vol_partition(label, plain, vx, rh=False)
    check("without a guard atlas the fill takes the grey matter beside the ventricle",
          label[c] == 2 and res["lh"][c] == 3 and res["info"]["guard_ml"] == 0.0)
    res = cat_surf.vol_partition(label, guarded, vx, rh=False, parts=True)
    check("the guard keeps it, and the ventricle beside it is still filled",
          res["lh"][c] == 2 and res["parts"][c] & P["guard"] and
          not res["parts"][c] & P["fill"] and res["info"]["guard_ml"] > 0.0 and
          res["lh"][42, 50, 62] == 3)
    check("guard=False switches it off",
          cat_surf.vol_partition(label, guarded, vx, rh=False, guard=False)["lh"][c] == 3)

    one_side = plain & ~np.uint16(R["right"])
    for name, call, error in (
            ("roles without a right hemisphere",
             lambda: cat_surf.vol_partition(label, one_side, vx), ValueError),
            ("roles on another grid",
             lambda: cat_surf.vol_partition(label, plain[:-1], vx), ValueError),
            ("roles with fractions",
             lambda: cat_surf.vol_partition(label, plain + 0.5, vx), ValueError),
            ("a voxel size that is not finite",
             lambda: cat_surf.vol_partition(label, plain, (0.5, np.inf, 0.5)), ValueError),
            ("a negative length",
             lambda: cat_surf.vol_partition(label, plain, vx, fill_reach=-1), ValueError),
            ("a length that is not finite",
             lambda: cat_surf.vol_partition(label, plain, vx, mask_open=np.nan),
             ValueError)):
        check(f"{name} raises {error.__name__}", _raises(call, error))


def test_vol_partition_resample():
    section("vol_partition_resample: a hemisphere map on isotropic voxels")
    vx = (0.5, 0.5, 0.5)
    label, aseg, _ = _partition_phantom()
    lh = cat_surf.vol_partition(label, cat_surf.vol_partition_roles_aseg(aseg), vx,
                                rh=False)["lh"]

    def source_voxels(lattice, shape):
        """The voxel of the source at every voxel of the output."""
        ijk = np.stack(np.meshgrid(*(np.arange(n) for n in shape), indexing="ij"),
                       axis=-1)
        return ijk @ lattice[:3, :3].T + lattice[:3, 3]

    # the same voxel size: a crop of the source with 2 mm = 4 voxels around it
    out, lattice = cat_surf.vol_partition_resample(lh, vx, 0.5, 2.0)
    start = lattice[:3, 3]
    check("the map is float32, the lattice a 4 x 4 matrix of steps and starts",
          out.dtype == np.float32 and lattice.shape == (4, 4) and
          lattice.dtype == np.float64 and
          np.array_equal(lattice[:3, :3], np.diag(np.diag(lattice)[:3])) and
          lattice[3].tolist() == [0, 0, 0, 1])
    check("at the same voxel size: steps of one voxel from a voxel centre",
          np.diag(lattice).tolist() == [1, 1, 1, 1] and
          np.array_equal(start, np.floor(start)), str(lattice))
    pos = source_voxels(lattice, out.shape).astype(int)
    crop = lh[pos[..., 0], pos[..., 1], pos[..., 2]]
    check("... and the map is the source at the voxels the lattice names",
          np.abs(out - crop).max() < 1e-3, f"{np.abs(out - crop).max():.3g}")
    content = np.argwhere(lh > 1)
    check("the box keeps the content with its border",
          (content.min(axis=0) >= start + 4).all() and
          (content.max(axis=0) < start + np.array(out.shape) - 4).all())
    out1, lattice1 = cat_surf.vol_partition_resample(lh, vx, 0.5, 1.0)
    check("border is a length in mm: 1 mm less is 2 voxels less on every side",
          np.array_equal(lattice1[:3, 3], start + 2) and
          out1.shape == tuple(n - 4 for n in out.shape), f"{out1.shape} {lattice1[:3, 3]}")
    default = cat_surf.vol_partition_defaults()["border"]
    a, la = cat_surf.vol_partition_resample(lh, vx, 0.5)
    b, lb = cat_surf.vol_partition_resample(lh, vx, 0.5, default)
    check("border is the default of CAT_VolPartition when left out",
          np.array_equal(a, b) and np.array_equal(la, lb) and a.shape != out.shape)

    # voxels of a third: every third one lies on a voxel centre of the source
    fine, lattice = cat_surf.vol_partition_resample(lh, vx, 0.5 / 3.0, 1.0)
    pos = source_voxels(lattice, fine.shape)
    shared = np.all(np.abs(pos - np.rint(pos)) < 1e-6, axis=-1)
    at = np.rint(pos[shared]).astype(int)
    check("vox is the size of the output voxels: a third gives steps of a third",
          np.allclose(np.diag(lattice)[:3], 1 / 3) and shared.sum() > 1000,
          f"{np.diag(lattice)} {int(shared.sum())}")
    check("... the finer map holds the source where the lattices share a "
          "voxel centre and stays within its range",
          np.abs(fine[shared] - lh[at[:, 0], at[:, 1], at[:, 2]]).max() < 1e-3 and
          fine.min() >= 1 and fine.max() <= 3)

    # the voxel sizes belong to the axes
    _, lattice = cat_surf.vol_partition_resample(lh[:, :, ::2], (0.5, 0.5, 1.0), 0.5, 2.0)
    check("voxelsize is one value per axis: a step is vox / voxelsize",
          np.diag(lattice).tolist() == [1, 1, 0.5, 1], str(np.diag(lattice)))
    _, lattice = cat_surf.vol_partition_resample(lh[::2], (1.0, 0.5, 0.5), 0.25, 2.0)
    check("... along x as well", np.diag(lattice).tolist() == [0.25, 0.5, 0.5, 1],
          str(np.diag(lattice)))

    for name, call in (
            ("vox 0", lambda: cat_surf.vol_partition_resample(lh, vx, 0.0)),
            ("a negative border",
             lambda: cat_surf.vol_partition_resample(lh, vx, 0.5, -1.0)),
            ("vox that is not finite",
             lambda: cat_surf.vol_partition_resample(lh, vx, np.nan)),
            ("voxelsize and vox exchanged",
             lambda: cat_surf.vol_partition_resample(lh, 0.5, vx)),
            ("a map with a NaN",
             lambda: cat_surf.vol_partition_resample(np.where(lh > 2.5, np.nan, lh),
                                                     vx, 0.5)),
            ("a map without content",
             lambda: cat_surf.vol_partition_resample(np.ones_like(lh), vx, 0.5)),
            ("a single slice",
             lambda: cat_surf.vol_partition_resample(lh[:, :, :1], vx, 0.5))):
        check(f"{name} raises ValueError", _raises(call, ValueError, TypeError))
    # The size of the output is bounded in the library (32767 voxels along an
    # axis, 2**28 in all), before it allocates.  Checked with a map that is
    # small in either case -- 2 x 2 x 40000 voxels -- and never with a tiny
    # vox: without the bound that call takes all the memory there is.
    thin = np.full((2, 2, 40), 2.0, np.float32)
    check("an output of more than 32767 voxels along an axis raises ValueError",
          _raises(lambda: cat_surf.vol_partition_resample(thin, (0.5, 0.5, 500.0),
                                                          0.5, 0.0), ValueError))


def test_cli_vol_las():
    section("cli.vol_las: the files CAT_VolLas writes")
    img, label = _las_phantom(bias=0.10, gm_gain=0.2, noise=3.0, seed=2)
    vx = (1.5, 1.5, 1.5)
    affine = np.diag([1.5, 1.5, 1.5, 1.0])
    affine[:3, 3] = (-50.0, -60.0, -40.0)

    with tempfile.TemporaryDirectory() as tmp:
        def path(name):
            return os.path.join(tmp, name)

        t1, lab = path("t1.nii"), path("label.nii")
        _write_nifti(t1, img, affine)
        _write_nifti(lab, label, affine)

        info = cli.vol_las(t1, lab, las_file=path("las.nii"),
                           global_file=path("global.nii"),
                           fields_file=path("fields.nii"),
                           samples_file=path("samples.nii"))
        ref = cat_surf.vol_las(img, label, vx, global_=True, fields=True, samples=True)
        got = {k: _read_nifti(path(k + ".nii")) for k in ("las", "global", "fields",
                                                          "samples")}
        check("las, global, fields and samples are those of the array API",
              all(np.array_equal(got[k]["data"], ref[k]) for k in got))
        check("float32, three volumes of fields, uint8 samples, unscaled",
              [got[k]["datatype"] for k in ("las", "global", "fields", "samples")]
              == [16, 16, 16, 2] and got["fields"]["data"].shape == img.shape + (3,) and
              all(g["scaling"] == (1.0, 0.0) for g in got.values()))
        check("the header is that of the image",
              all(np.array_equal(g["srow"], affine[:3].astype(np.float32)) and
                  (g["qform_code"], g["sform_code"]) == (0, 1) and
                  g["pixdim"][1:4] == (1.5, 1.5, 1.5) for g in got.values()))
        check("it returns the estimate of the array API", info == ref["info"])

        cli.vol_las(t1, lab, las_file=path("opt.nii"), strength=0.5, fwhm_wm=10,
                    fwhm_gm=9, pure=0.2, peaks=(100, 300, 400))
        check("the options reach the library",
              np.array_equal(_read_nifti(path("opt.nii"))["data"],
                             cat_surf.vol_las(img, label, vx, strength=0.5, fwhm_wm=10,
                                              fwhm_gm=9, pure=0.2,
                                              peaks=(100, 300, 400))["las"]))
        check("the image comes first, the label map second",
              _raises(lambda: cli.vol_las(lab, t1, las_file=path("x.nii")),
                      RuntimeError, ValueError) and not os.path.exists(path("x.nii")))
        cli.vol_las(t1, lab, las_file=path("las.nii.gz"))
        check("a .nii.gz output is compressed",
              np.array_equal(_read_nifti(path("las.nii.gz"))["data"], ref["las"]))

        # an atlas in template space, on a grid of its own, and the identity
        # as the inverse deformation: no voxel centre of the image lies on a
        # voxel border of the atlas
        atlas = np.zeros((40, 44, 36), np.uint8)
        atlas[13:20, 18:26, 14:22] = 9
        atlas[20:27, 18:26, 14:22] = 10
        atlas_affine = np.diag([2.5, 2.5, 2.5, 1.0])
        atlas_affine[:3, 3] = (-46.0, -55.0, -42.0)
        on_grid, world = _nearest_labels(atlas, atlas_affine, affine, img.shape)
        deep = on_grid > 0
        img2, label2 = img.copy(), label.copy()
        img2[deep] -= 40.0
        label2[deep] = 2.6
        _write_nifti(path("t1b.nii"), img2, affine)
        _write_nifti(path("labelb.nii"), label2, affine)
        _write_nifti_nd(path("atlas.nii"), atlas, atlas_affine)
        _write_nifti_nd(path("iy.nii"), world[:, :, :, None, :], affine)
        cli.vol_las(path("t1b.nii"), path("labelb.nii"), las_file=path("sub.nii"),
                    samples_file=path("subs.nii"), subcortical=1,
                    atlas_file=path("atlas.nii"), iy_file=path("iy.nii"))
        ref1 = cat_surf.vol_las(img2, label2, vx, atlas=on_grid, subcortical=1,
                                samples=True)
        marked = (_read_nifti(path("subs.nii"))["data"] & cat_surf.LAS_SAMPLES["region"]) > 0
        check("atlas_file and iy_file put the atlas on the image: the result "
              "is that of the array API with the atlas sampled in numpy",
              deep.sum() > 2000 and
              np.array_equal(_read_nifti(path("sub.nii"))["data"], ref1["las"]) and
              marked.sum() > 1000 and not (marked & ~deep).any(),
              f"{int(deep.sum())} voxels of the atlas, {int(marked.sum())} marked")

        # the simplified LAS: classes from the rounded label map, or a file
        rounded = np.floor(label + 0.5)
        gm, wm, csf = rounded == 2, rounded == 3, rounded == 1
        none = cli.vol_las(t1, lab, las_file=path("simple.nii"),
                           fields_file=path("simplef.nii"), simple=True)
        ref = cat_surf.vol_las_simple(img, gm, wm, csf, fields=True)
        check("simple writes las and fields of vol_las_simple for the classes "
              "of the rounded label map, and returns None",
              none is None and
              np.array_equal(_read_nifti(path("simple.nii"))["data"], ref["las"]) and
              np.array_equal(_read_nifti(path("simplef.nii"))["data"], ref["fields"]))
        # GM, WM and CSF as the first three volumes; a class is above 128 of 255
        prob = np.stack([gm, wm, csf, rounded == 0], axis=-1)
        other = prob.copy()
        other[..., 0] &= label < 2.2            # a narrower grey matter class
        _write_nifti_nd(path("prob.nii"), (other * 230).astype(np.uint8), affine)
        _write_nifti_nd(path("prob01.nii"), (other * 0.9).astype(np.float32), affine)
        ref = cat_surf.vol_las_simple(img, other[..., 0], other[..., 1], other[..., 2],
                                      peaks=(0, 0, 800), lasstr=0.5)["las"]
        for name in ("prob.nii", "prob01.nii"):
            cli.vol_las(t1, lab, las_file=path("p.nii"), simple=True,
                        prob_file=path(name), peaks=(0, 0, 800), lasstr=0.5)
            check(f"prob_file gives the classes GM, WM, CSF "
                  f"({'0..255' if name == 'prob.nii' else '0..1'}), with peaks "
                  "and lasstr",
                  np.array_equal(_read_nifti(path("p.nii"))["data"], ref))

        for name, call, errors in (
                ("no output", lambda: cli.vol_las(t1, lab), (ValueError,)),
                ("prob_file without simple",
                 lambda: cli.vol_las(t1, lab, las_file=path("x.nii"),
                                     prob_file=path("prob.nii")), (ValueError,)),
                ("simple with global_file",
                 lambda: cli.vol_las(t1, lab, global_file=path("x.nii"), simple=True),
                 (ValueError,)),
                ("subcortical 1 without an atlas",
                 lambda: cli.vol_las(t1, lab, las_file=path("x.nii"), subcortical=1),
                 (ValueError,)),
                ("atlas_file without iy_file",
                 lambda: cli.vol_las(t1, lab, las_file=path("x.nii"),
                                     atlas_file=path("atlas.nii")), (ValueError,)),
                ("an option out of range",
                 lambda: cli.vol_las(t1, lab, las_file=path("x.nii"), pure=0),
                 (ValueError,)),
                ("a label map on another grid",
                 lambda: cli.vol_las(t1, path("atlas.nii"), las_file=path("x.nii")),
                 (ValueError,)),
                ("a missing image",
                 lambda: cli.vol_las(path("none.nii"), lab, las_file=path("x.nii")),
                 (OSError,)),
                ("an output in a missing directory",
                 lambda: cli.vol_las(t1, lab, las_file=path("none/x.nii")),
                 (OSError,))):
            check(f"{name} raises {errors[0].__name__}",
                  _raises(call, *errors) and not os.path.exists(path("x.nii")))

        # what the audit of 2026-12 found in the file handling
        import struct
        import warnings
        from cat_surf import _vol

        plain = cat_surf.vol_las(img, label, vx)["las"]
        with open(path("notes.txt"), "w") as f:
            f.write("keep me")
        check("an output libCAT cannot write raises OSError, before the work "
              "and without removing the file of that name",
              _raises(lambda: cli.vol_las(t1, lab, las_file=path("notes.txt"),
                                          global_file=path("x.nii")), OSError) and
              open(path("notes.txt")).read() == "keep me" and
              not os.path.exists(path("x.nii")))
        with open(t1, "rb") as f:
            raw = f.read()
        with open(path("cut.nii"), "wb") as f:
            f.write(raw[:352 + (len(raw) - 352) * 3 // 5])
        check("a truncated image raises OSError instead of being read as zeros",
              _raises(lambda: cli.vol_las(path("cut.nii"), lab, las_file=path("x.nii")),
                      OSError) and not os.path.exists(path("x.nii")))
        moved = affine.copy()
        moved[0, 3] += 30.0
        _write_nifti(path("label_moved.nii"), label, moved)
        check("a label map of the same size somewhere else raises ValueError",
              _raises(lambda: cli.vol_las(t1, path("label_moved.nii"),
                                          las_file=path("x.nii")), ValueError) and
              not os.path.exists(path("x.nii")))
        _write_nifti_nd(path("iy_moved.nii"), world[:, :, :, None, :], moved)
        check("... and so does an inverse deformation",
              _raises(lambda: cli.vol_las(path("t1b.nii"), path("labelb.nii"),
                                          las_file=path("x.nii"), subcortical=1,
                                          atlas_file=path("atlas.nii"),
                                          iy_file=path("iy_moved.nii")), ValueError) and
              not os.path.exists(path("x.nii")))
        # the display range and slice timing of the image say nothing about
        # the normalised image: cal_max, cal_min at 124, slice_end at 120
        ranged = bytearray(raw)
        struct.pack_into("<ff", ranged, 124, 4095.0, 10.0)
        struct.pack_into("<h", ranged, 120, 40)
        with open(path("t1cal.nii"), "wb") as f:
            f.write(bytes(ranged))
        cli.vol_las(path("t1cal.nii"), lab, las_file=path("cal.nii"))
        with open(path("cal.nii"), "rb") as f:
            out = f.read()
        check("the display range and slice timing of the image are not written "
              "into its normalised image",
              struct.unpack_from("<ff", out, 124) == (0.0, 0.0) and
              struct.unpack_from("<h", out, 120)[0] == 0 and
              np.array_equal(_read_nifti(path("cal.nii"))["data"], plain))
        _write_nifti_nd(path("t4.nii"), np.stack([img, 0.5 * img], axis=-1)
                        .astype(np.float32), affine)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            cli.vol_las(path("t4.nii"), lab, las_file=path("t4las.nii"))
        check("of an image with several volumes the first one is used, with a "
              "warning",
              len(caught) == 1 and "volumes" in str(caught[0].message) and
              np.array_equal(_read_nifti(path("t4las.nii"))["data"], plain))
        check("text is no number: peaks=\"123\" and pure=\"0.2\" raise ValueError",
              _raises(lambda: cli.vol_las(t1, lab, las_file=path("x.nii"), peaks="123"),
                      ValueError) and
              _raises(lambda: cli.vol_las(t1, lab, las_file=path("x.nii"), pure="0.2"),
                      ValueError) and not os.path.exists(path("x.nii")))
        check("a header that was not read from a file raises instead of "
              "crashing",
              _raises(lambda: _vol._NiftiHeader().shape, ValueError) and
              _raises(lambda: _vol._NiftiHeader().write(path("x.nii"), img),
                      ValueError))


def test_cli_vol_partition():
    section("cli.vol_partition: the files CAT_VolPartition writes")
    label, aseg, nmm = _partition_phantom(patch=True)
    vx = (0.5, 0.5, 0.5)
    # x reversed, as most images are stored
    affine = np.array([[-0.5, 0, 0, 30.0], [0, 0.5, 0, -25.0], [0, 0, 0.5, -20.0],
                       [0, 0, 0, 1.0]])
    affine32 = affine.astype(np.float32)
    roles = cat_surf.vol_partition_roles_nmm(nmm, cat_surf.vol_partition_roles_aseg(aseg))

    with tempfile.TemporaryDirectory() as tmp:
        def path(name):
            return os.path.join(tmp, name)

        lab, atl, grd = path("label.nii"), path("aseg.nii"), path("nmm.nii")
        _write_nifti(lab, label, affine)
        _write_nifti_nd(atl, aseg, affine)
        _write_nifti_nd(grd, nmm, affine)

        info = cli.vol_partition(lab, atl, lh_file=path("lh.nii"), rh_file=path("rh.nii"),
                                 parts_file=path("parts.nii"), guard_file=grd)
        ref = cat_surf.vol_partition(label, roles, vx, parts=True)
        got = {k: _read_nifti(path(k + ".nii")) for k in ("lh", "rh", "parts")}
        check("lh, rh and parts are those of the array API, with the guard atlas",
              all(np.array_equal(got[k]["data"], ref[k]) for k in got) and
              ref["info"]["guard_ml"] > 0.0)
        check("float32 maps, uint8 parts, unscaled, with the header of the label map",
              [got[k]["datatype"] for k in ("lh", "rh", "parts")] == [16, 16, 2] and
              all(g["scaling"] == (1.0, 0.0) and np.array_equal(g["srow"], affine32[:3])
                  and (g["qform_code"], g["sform_code"]) == (0, 1) and
                  g["pixdim"][1:4] == (0.5, 0.5, 0.5) for g in got.values()))
        check("it returns the estimate of the array API", info == ref["info"])

        cli.vol_partition(lab, atl, lh_file=path("reach.nii"), fill_reach=1,
                          ventricle_reach=0)
        want = cat_surf.vol_partition(label, cat_surf.vol_partition_roles_aseg(aseg), vx,
                                      rh=False, fill_reach=1, ventricle_reach=0)["lh"]
        check("fill_reach and ventricle_reach reach the library, and without "
              "guard_file there is no guard",
              np.array_equal(_read_nifti(path("reach.nii"))["data"], want) and
              not np.array_equal(want, ref["lh"]))
        check("the label map comes first, the atlas second",
              _raises(lambda: cli.vol_partition(atl, lab, lh_file=path("x.nii")),
                      ValueError, RuntimeError) and not os.path.exists(path("x.nii")))

        # atlases in template space: voxels of 1 mm on a grid of their own,
        # the identity as the inverse deformation.  No voxel centre of the
        # label map lies on a voxel border of the atlases.
        tpl_affine = np.diag([1.0, 1.0, 1.0, 1.0])
        tpl_affine[:3, 3] = (-35.25, -30.25, -25.25)
        tpl_shape = (70, 60, 62)
        tpl_aseg = _nearest_labels(aseg, affine, tpl_affine, tpl_shape)[0]
        tpl_nmm = _nearest_labels(nmm, affine, tpl_affine, tpl_shape)[0]
        on_grid, world = _nearest_labels(tpl_aseg, tpl_affine, affine, label.shape)
        guard_on_grid = _nearest_labels(tpl_nmm, tpl_affine, affine, label.shape)[0]
        _write_nifti_nd(path("tpl_aseg.nii"), tpl_aseg, tpl_affine)
        _write_nifti_nd(path("tpl_nmm.nii"), tpl_nmm, tpl_affine)
        _write_nifti_nd(path("iy.nii"), world[:, :, :, None, :], affine)
        cli.vol_partition(lab, path("tpl_aseg.nii"), lh_file=path("tlh.nii"),
                          rh_file=path("trh.nii"), iy_file=path("iy.nii"),
                          guard_file=path("tpl_nmm.nii"))
        tpl_roles = cat_surf.vol_partition_roles_nmm(
            guard_on_grid, cat_surf.vol_partition_roles_aseg(on_grid))
        want = cat_surf.vol_partition(label, tpl_roles, vx)
        check("iy_file puts both atlases on the label map: the maps are those "
              "of the array API with the atlases sampled in numpy",
              np.array_equal(_read_nifti(path("tlh.nii"))["data"], want["lh"]) and
              np.array_equal(_read_nifti(path("trh.nii"))["data"], want["rh"]) and
              want["lh"][30, 50, 60] == 3 and want["rh"][90, 50, 60] == 3 and
              want["lh"][90, 50, 60] == 1)

        # vox: the maps on isotropic voxels, cropped, parts on the native grid
        cli.vol_partition(lab, atl, lh_file=path("lh03.nii"), rh_file=path("rh03.nii"),
                          parts_file=path("parts03.nii"), guard_file=grd, vox=0.3,
                          border=1.5)
        for side in ("lh", "rh"):
            out, lattice = cat_surf.vol_partition_resample(ref[side], vx, 0.3, 1.5)
            got = _read_nifti(path(side + "03.nii"))
            matrix = (affine32.astype(np.float64) @
                      lattice.astype(np.float32).astype(np.float64)).astype(np.float32)
            check(f"vox: {side} is vol_partition_resample of the native map",
                  np.array_equal(got["data"], out) and got["datatype"] == 16)
            check("... its sform is the affine of the label map times the "
                  "lattice, its voxel size vox",
                  np.array_equal(got["srow"], matrix[:3]) and
                  got["pixdim"][1:4] == (np.float32(0.3),) * 3 and
                  (got["qform_code"], got["sform_code"]) == (0, 1),
                  f"{np.abs(got['srow'] - matrix[:3]).max():.3g} {got['pixdim'][:4]}")
        got = _read_nifti(path("parts03.nii"))
        check("... and parts stays on the grid of the label map",
              np.array_equal(got["data"], ref["parts"]) and
              np.array_equal(got["srow"], affine32[:3]))
        cli.vol_partition(lab, atl, lh_file=path("lh05.nii"), guard_file=grd, vox=0.5)
        check("border is the default of CAT_VolPartition when left out",
              np.array_equal(_read_nifti(path("lh05.nii"))["data"],
                             cat_surf.vol_partition_resample(ref["lh"], vx, 0.5)[0]))

        # an image with a qform only keeps one: same quaternion, moved offset
        _write_nifti_nd(path("labelq.nii"), label, affine, qform=True)
        cli.vol_partition(path("labelq.nii"), atl, lh_file=path("lhq.nii"),
                          guard_file=grd, vox=0.3, border=1.5)
        out, lattice = cat_surf.vol_partition_resample(ref["lh"], vx, 0.3, 1.5)
        got = _read_nifti(path("lhq.nii"))
        offset = (affine @ lattice)[:3, 3]
        check("vox with a qform: the same map, the qform moved to the lattice",
              np.array_equal(got["data"], out) and
              (got["qform_code"], got["sform_code"]) == (1, 0) and
              got["pixdim"][0] == -1.0 and
              np.allclose(got["quatern"], (0, 1, 0), atol=1e-6) and
              np.allclose(got["qoffset"], offset, atol=1e-4) and
              np.allclose(got["pixdim"][1:4], 0.3, atol=1e-6),
              f"{got['quatern']} {got['qoffset']} for {offset}")

        for name, call, errors in (
                ("no output", lambda: cli.vol_partition(lab, atl), (ValueError,)),
                ("an atlas on another grid without iy_file",
                 lambda: cli.vol_partition(lab, path("tpl_aseg.nii"),
                                           lh_file=path("x.nii")), (ValueError,)),
                ("an atlas without hemispheres",
                 lambda: cli.vol_partition(lab, grd, lh_file=path("x.nii")),
                 (ValueError,)),
                ("a negative reach",
                 lambda: cli.vol_partition(lab, atl, lh_file=path("x.nii"),
                                           fill_reach=-1), (ValueError,)),
                ("a negative vox",
                 lambda: cli.vol_partition(lab, atl, lh_file=path("x.nii"), vox=-1),
                 (ValueError,)),
                ("a missing atlas",
                 lambda: cli.vol_partition(lab, path("none.nii"), lh_file=path("x.nii")),
                 (OSError,)),
                ("an output in a missing directory",
                 lambda: cli.vol_partition(lab, atl, lh_file=path("none/x.nii")),
                 (OSError,))):
            check(f"{name} raises {errors[0].__name__}",
                  _raises(call, *errors) and not os.path.exists(path("x.nii")))

        # the same number of voxels is not the same grid
        moved = affine.copy()
        moved[1, 3] += 20.0
        _write_nifti_nd(path("aseg_moved.nii"), aseg, moved)
        check("an atlas of the same size somewhere else, without iy_file, "
              "raises ValueError",
              _raises(lambda: cli.vol_partition(lab, path("aseg_moved.nii"),
                                                lh_file=path("x.nii")), ValueError) and
              not os.path.exists(path("x.nii")))
        with open(path("notes.txt"), "w") as f:
            f.write("keep me")
        check("an output libCAT cannot write raises OSError and leaves the "
              "file of that name alone",
              _raises(lambda: cli.vol_partition(lab, atl, lh_file=path("x.nii"),
                                                rh_file=path("notes.txt")), OSError) and
              open(path("notes.txt")).read() == "keep me" and
              not os.path.exists(path("x.nii")))


def _shell(radius_white, radius_pial, n):
    """Spherical shell of grey matter around white matter on 0.5 mm voxels,
    with one voxel of partial volume at the borders: (label map, affine)."""
    c = (np.arange(n) - (n - 1) / 2.0) * 0.5
    r = np.sqrt(c[:, None, None] ** 2 + c[None, :, None] ** 2 + c[None, None, :] ** 2)
    label = (1.0 + np.clip((radius_pial - r) / 0.5 + 0.5, 0.0, 1.0) +
             np.clip((radius_white - r) / 0.5 + 0.5, 0.0, 1.0))
    affine = np.diag([0.5, 0.5, 0.5, 1.0])
    affine[:3, 3] = c[0]
    return label.astype(np.float32), affine


def test_surface_qa():
    section("glued_sulci / thickness_shape")
    v, f = _icosphere(4, 10.0)
    one = cat_surf.glued_sulci(v, f)
    check("a sphere touches itself nowhere",
          one["glued_vertices"] == 0 and one["contact_pairs"] == 0 and
          one["n_vertices"] == len(v) and abs(one["area"] / (400 * np.pi) - 1.0) < 0.01,
          str(one))

    # two spheres 0.4 mm apart: their near caps face each other
    vv = np.vstack([v, v + [20.4, 0.0, 0.0]])
    ff = np.vstack([f, f + len(v)]).astype(np.int32)
    two = cat_surf.glued_sulci(vv, ff, mask=True)
    check("two surfaces that nearly touch are glued at the contact only",
          0 < two["glued_vertices"] < 0.05 * len(vv) and
          two["mask"].sum() == two["glued_vertices"] and
          np.all(np.abs(vv[two["mask"], 0] - 10.2) < 0.4) and
          two["glued_fraction"] == two["glued_vertices"] / len(vv), str(two))
    check("a smaller radius finds nothing",
          cat_surf.glued_sulci(vv, ff, radius=0.3)["glued_vertices"] == 0)
    check("a radius of 0 raises ValueError",
          _raises(lambda: cat_surf.glued_sulci(v, f, radius=0.0), ValueError))

    x = np.array([0.2, 2.0, 2.0, 2.5, 3.0, 3.5, 6.0, np.nan])
    s = cat_surf.thickness_shape(x)
    y = x[(x >= 1.0) & np.isfinite(x)]
    skew = ((y - y.mean()) ** 3).mean() / ((y - y.mean()) ** 2).mean() ** 1.5
    check("median, upper skewness and high fraction",
          s["n_vertices"] == 7 and s["median"] == 2.5 and
          abs(s["upper_skewness"] - skew) < 1e-12 and
          abs(s["high_fraction"] - 1.0 / 7.0) < 1e-15, str(s))
    check("what is not defined is None",
          cat_surf.thickness_shape([])["median"] is None and
          cat_surf.thickness_shape([2.0, 3.0])["upper_skewness"] is None and
          cat_surf.thickness_shape([np.nan])["high_fraction"] is None)


def test_surf_estimate():
    section("surf_estimate: the chain as arrays")
    label, affine = _shell(18.0, 21.0, 104)
    before = label.copy()
    steps = []
    res = cat_surf.surf_estimate((label, affine),
                                 step=lambda name, sec: steps.append((name, sec)))
    names = ["projection-based thickness", "marching cubes", "mesh reduction",
             "deformation", "thickness on the surface", "pial and white surfaces",
             "folding correction", "vertex area", "surface QA", "spherical map"]
    check("every step begins and ends, in order",
          [n for n, _ in steps] == [n for n in names for _ in (0, 1)] and
          all((sec is None) == (i % 2 == 0) for i, (_, sec) in enumerate(steps)),
          str(steps))
    check("the label map is not changed", np.array_equal(label, before))

    def radius(key):
        return np.linalg.norm(res[key][0], axis=1).mean()
    check("white, central and pial surface at their borders",
          abs(radius("white") - 18.0) < 0.2 and abs(radius("central") - 19.5) < 0.2 and
          abs(radius("pial") - 21.0) < 0.2,
          f"{radius('white'):.2f} {radius('central'):.2f} {radius('pial'):.2f}")
    n = res["n_vertices"]
    check("one vertex set, one value per vertex",
          all(len(res[k][0]) == n for k in ("central", "pial", "white", "sphere")) and
          all(res[k].shape == (n,) for k in ("thickness", "pbt", "area")))
    check("a thickness near 3 mm, genus 0, nothing glued, a spherical map",
          2.7 < res["pbt"].mean() < 3.1 and res["euler"] == 2 and
          res["glued_sulci"]["glued_vertices"] == 0 and not res["sphere_failed"] and
          abs(res["sphere_map"]["degree"] - 1.0) < 1e-3)
    check("the measures are those of the functions",
          res["glued_sulci"] == cat_surf.glued_sulci(*res["central"]) and
          res["thickness_shape"] == cat_surf.thickness_shape(
              res["thickness"].astype(np.float32)))
    check("what was not asked for is None",
          res["sphere_reg"] is None and res["gmt"] is None and
          res["barrier_reference_shared"] is None and res["barrier_reference"] > 2.0)


def test_surf_estimate_options():
    section("surf_estimate: options, initial surface and stopping")
    label, affine = _shell(6.0, 9.0, 64)
    vol = (label, affine)
    fast = dict(pial_white=False, sphere=False, volumes=True)
    own = cat_surf.surf_estimate(vol, **fast)
    ref = cat_surf.surf_estimate_barrier_reference(vol)
    check("the reference of the label map is the one the chain reports",
          abs(own["barrier_reference"] - ref) < 1e-6)
    both = cat_surf.surf_estimate(vol, contra=vol, **fast)
    given = cat_surf.surf_estimate(vol, barrier_ref_contra=ref, **fast)
    check("two equal hemispheres share their reference and nothing changes",
          both["barrier_reference_shared"] == given["barrier_reference_shared"] and
          abs(both["barrier_reference_shared"] - ref) < 1e-12 and
          np.array_equal(own["gmt"], both["gmt"]) and
          np.array_equal(own["central"][0], both["central"][0]))
    check("volumes on the grid of the label map",
          own["gmt"].shape == own["ppm"].shape == label.shape and
          own["ppm"].min() >= 0.0 and own["ppm"].max() <= 1.0)
    check("no pial or white surface and no sphere",
          own["pial"] is None and own["white"] is None and own["sphere"] is None and
          own["sphere_map"] is None and not own["sphere_failed"])

    first = cat_surf.surf_estimate(vol, initial=own["central"], **fast)
    check("an initial surface keeps its mesh",
          np.array_equal(first["central"][1], own["central"][1]) and
          np.abs(first["central"][0] - own["central"][0]).max() < 0.3)

    seen = []

    def stop(name, seconds):
        seen.append(name)
        if name == "deformation" and seconds is None:
            raise KeyboardInterrupt("enough")
    check("an exception of the step callback stops the chain and is passed on",
          _raises(lambda: cat_surf.surf_estimate(vol, step=stop, **fast),
                  KeyboardInterrupt) and seen[-1] == "deformation")

    for name, keywords in (
            ("a negative median_filter", dict(median_filter=-1)),
            ("a pre_fwhm that is not finite", dict(pre_fwhm=np.nan)),
            ("a barrier_gmtfactor of 0", dict(barrier_gmtfactor=0.0)),
            ("contra and barrier_ref_contra", dict(contra=vol, barrier_ref_contra=ref)),
            ("a template without its sphere", dict(template=(own["central"], None))),
            ("a template without the sphere of the subject",
             dict(template=(own["central"], own["central"]), sphere=False)),
            ("an initial surface that is none", dict(initial=own["central"][0]))):
        check(f"{name} raises ValueError",
              _raises(lambda: cat_surf.surf_estimate(vol, **keywords), ValueError))


def test_surf_estimate_defaults():
    section("surf_estimate: defaults and options cannot drift")
    import inspect

    d = cat_surf.surf_estimate_defaults()
    check("surf_estimate_defaults() holds the values of "
          "CAT_SurfEstimateOptionsInit()",
          d == dict(vessel=True, median_filter=1, pre_fwhm=2.0,
                    correct_thickness=-0.05, barrier_gmtfactor=1.2, pial_white=True,
                    correct_folding=True, sphere=True), str(d))
    refined = cat_surf.surf_estimate_defaults(amap=True)
    check("a label map that AMAP refined takes another thickness correction "
          "and barrier gate, and nothing else",
          refined == {**d, "correct_thickness": 0.25, "barrier_gmtfactor": 1.5},
          str(refined))
    params = inspect.signature(cat_surf.surf_estimate).parameters
    check("every default is a keyword of surf_estimate that is None",
          all(k in params and params[k].default is None for k in d))
    params = inspect.signature(cli.surf_estimate).parameters
    fixed = [k for k, p in params.items() if k != "label_file" and
             p.default not in (None, False)]
    check("cli.surf_estimate: no default of its own", not fixed, str(fixed))
    source = _binary_options("CAT_SurfEstimate")
    if source is None:
        print("  skip Progs/CAT_SurfEstimate.c is not here: its options are "
              "not compared")
        return
    names = {"annot": "annots", "template": "template_files"}
    want = set()
    for name, kind in source[0].items():
        key = names.get(name, name.replace("-", "_"))
        if name.startswith("no-"):
            key = key[3:]
        want.add(key + ("_file" if kind == "STRING" and name not in names else ""))
    have = set(params) - {"label_file", "step"}
    check("cli.surf_estimate has the options of CAT_SurfEstimate",
          want == have, f"binary only {sorted(want - have)}, "
          f"mirror only {sorted(have - want)}")


def test_cli_surf_estimate():
    section("cli.surf_estimate: the files CAT_SurfEstimate writes")
    label, affine = _shell(18.0, 21.0, 104)
    with tempfile.TemporaryDirectory() as tmp:
        def path(name):
            return os.path.join(tmp, name)

        def outputs(prefix, keys, ext=""):
            return {k + "_file": path(prefix + k + ext) for k in keys}

        lab = path("lh.seg.nii")
        _write_nifti(lab, label, affine)
        meshes, values = ("central", "pial", "white", "sphere"), ("thickness", "pbt", "area")
        info = cli.surf_estimate(lab, **outputs("a.", meshes, ".gii"), **outputs("a.", values),
                                 gmt_file=path("gmt.nii"), report_file=path("a.json"))
        res = cat_surf.surf_estimate((label, affine), volumes=True)
        check("surfaces, values and volume are those of the array API",
              all(np.array_equal(a, b) for k in meshes for a, b in
                  zip(cat_surf.read_surface(path(f"a.{k}.gii")), res[k])) and
              all(np.array_equal(cat_surf.read_values(path("a." + k)),
                                 res[k].astype(np.float32)) for k in values) and
              np.array_equal(_read_nifti(path("gmt.nii"))["data"], res["gmt"]))
        check("the dict holds the measures and no array",
              info["euler"] == 2 and info["removed"] == [] and
              info["glued_sulci"] == res["glued_sulci"] and "central" not in info and
              "gmt" not in info)
        import json
        with open(path("a.json")) as f:
            report = json.load(f)
        check("the report is that of -report",
              report["n_vertices"] == res["n_vertices"] and report["label"] == lab and
              report["glued_sulci"]["vertices"] == 0 and
              report["sphere"]["made"] is True and report["sphere"]["registered"] is False,
              str(report))

        # the registration, to the surface itself, with an atlas of two labels
        z = res["central"][0][:, 2]
        table = [("low", 10, 20, 30), ("high", 40, 50, 60)]
        code = [r + 256 * g + 65536 * b for _, r, g, b in table]
        _write_annot(path("tpl.annot"), np.where(z > 0.0, code[1], code[0]), table)
        cli.surf_estimate(lab, annots=[(path("tpl.annot"), path("b.annot"))],
                          sphere_reg_file=path("b.reg.gii"),
                          template_files=(path("a.central.gii"), path("a.sphere.gii")))
        pair = (res["central"], res["sphere"])
        reg = cat_surf.spherical_demon(*pair, *pair, unfold=True)
        check("the registered sphere is that of spherical_demon",
              np.array_equal(cat_surf.read_surface(path("b.reg.gii"))[0], reg[0]))
        cli.surf_resample_annot(path("a.central.gii"), path("a.sphere.gii"),
                                path("b.reg.gii"), path("tpl.annot"), path("c.annot"))
        with open(path("b.annot"), "rb") as b, open(path("c.annot"), "rb") as c:
            check("the atlas is that of surf_resample_annot", b.read() == c.read())

        # a step that fails late: the results before it are kept
        points, faces = cat_surf.read_surface(path("a.sphere.gii"))
        points = points.copy()
        points[100] = np.nan
        cat_surf.write_surface(path("bad.sphere.gii"), points, faces)
        for name in ("d.reg.gii", "d.annot"):
            with open(path(name), "w") as f:
                f.write("of an earlier run")
        error = None
        try:
            cli.surf_estimate(lab, central_file=path("d.central.gii"), pial_white=False,
                              sphere_file=path("d.sphere.gii"),
                              sphere_reg_file=path("d.reg.gii"),
                              annots=[(path("tpl.annot"), path("d.annot"))],
                              template_files=(path("a.central.gii"), path("bad.sphere.gii")),
                              report_file=path("d.json"))
        except cat_surf.SurfEstimateError as e:
            error = e
        check("a failing registration raises SurfEstimateError with the step "
              "and the results before it",
              error is not None and error.step == "spherical registration" and
              error.result["central"] is not None and error.result["sphere"] is not None and
              error.result["sphere_reg"] is None, str(error))
        with open(path("d.json")) as f:
            report = json.load(f)
        check("... whose files are written, and those of an earlier run removed",
              os.path.exists(path("d.central.gii")) and os.path.exists(path("d.sphere.gii")) and
              not os.path.exists(path("d.reg.gii")) and not os.path.exists(path("d.annot")) and
              report["sphere"]["made"] is True and report["sphere"]["registered"] is False)

        # a mesh too coarse to be inflated: no sphere, everything else
        small, small_affine = _shell(6.0, 9.0, 64)
        _write_nifti(path("small.nii"), small, small_affine)
        info = cli.surf_estimate(path("small.nii"), central_file=path("a.central.gii"),
                                 pial_white=False, sphere_file=path("a.sphere.gii"))
        check("without a spherical map the other files are written, and the "
              "sphere of the earlier run is removed",
              info["sphere_failed"] and info["sphere_map"]["degree"] < 0.5 and
              info["removed"] == [path("a.sphere.gii")] and
              not os.path.exists(path("a.sphere.gii")) and
              len(cat_surf.read_surface(path("a.central.gii"))[0]) == info["n_vertices"])

        # -amap: the thickness correction of a label map that AMAP refined
        fast = dict(pial_white=False, pbt_file=path("e.pbt"))
        cli.surf_estimate(path("small.nii"), **fast)
        plain = cat_surf.read_values(path("e.pbt"))
        cli.surf_estimate(path("small.nii"), amap=True, **fast)
        refined = cat_surf.read_values(path("e.pbt"))
        direct = cat_surf.surf_estimate((small, small_affine), pial_white=False, sphere=False,
                                        correct_thickness=0.25, barrier_gmtfactor=1.5)["pbt"]
        check("amap=True is a thickness correction of 0.25 instead of -0.05 mm",
              np.array_equal(refined, direct.astype(np.float32)) and
              abs(refined.mean() - plain.mean() - 0.3) < 0.03,
              f"{refined.mean() - plain.mean():.3f}")

        for name, call, errors in (
                ("no output", lambda: cli.surf_estimate(lab), (ValueError,)),
                ("an atlas without a template",
                 lambda: cli.surf_estimate(lab, annots=[("a", path("x"))]), (ValueError,)),
                ("a pial surface with pial_white=False",
                 lambda: cli.surf_estimate(lab, pial_file=path("x"), pial_white=False),
                 (ValueError,)),
                ("a missing label map",
                 lambda: cli.surf_estimate(path("none.nii"), central_file=path("x")),
                 (OSError,)),
                ("an output in a missing folder",
                 lambda: cli.surf_estimate(lab, central_file=path("none/x")), (OSError,)),
                ("an atlas of another template",
                 lambda: cli.surf_estimate(lab, annots=[(path("tpl.annot"), path("x"))],
                                           template_files=(path("a.central.gii"),) * 2),
                 (ValueError,))):
            check(f"{name} raises {errors[0].__name__} and writes nothing",
                  _raises(call, *errors) and not os.path.exists(path("x")))


def test_segment_stages():
    section("stages of CAT_VolSegment: networks, bias, AMAP, dura, non-cortical GM, vessels")
    n = 60
    grid = np.indices((n, n, n), dtype=np.float32) - (n - 1) / 2
    r = np.sqrt((grid ** 2).sum(0))
    label = np.select([r < 8, r < 9, r < 18, r < 21, r < 24], [1, 2, 3, 2, 1], 0).astype(np.float32)
    level = np.array([0, 25, 60, 100], np.float32)
    field = np.exp(0.1 * grid[0] / n)
    image = level[label.astype(int)] * field
    vx = (1.0, 1.0, 1.0)
    affine = np.diag([-1.0, 1.0, 1.0, 1.0])
    affine[:3, 3] = [n / 2, -n / 2, -n / 2]

    seen = []

    def brighter_half(name, x):
        seen.append((name, x.shape))
        bright = (x > 0.5 * x.max()).astype(np.float32)
        return np.concatenate([1 - bright, bright], axis=1)

    mask, prob = cat_surf.vol_brainnet_strip(image, affine, brighter_half)
    check("vol_brainnet_strip finds the head on 128^3 voxels and the brain on 256^3",
          seen == [("brain_extraction_bbox_model", (1, 1, 128, 128, 128)),
                   ("brain_extraction_model", (1, 1, 256, 256, 256))], str(seen))
    check("... and returns mask and probability on the grid of the image",
          mask.shape == prob.shape == image.shape and mask.dtype == np.uint8 and
          set(np.unique(mask)) == {0, 1})
    check("what the function raises comes through",
          _raises(lambda: cat_surf.vol_brainnet_strip(image, affine, lambda name, x: 1 / 0),
                  ZeroDivisionError))
    check("a result of the wrong shape is refused",
          _raises(lambda: cat_surf.vol_brainnet_strip(image, affine, lambda name, x: x),
                  ValueError))

    big = np.diag([4.0, 4.0, 4.0, 1.0])
    scaled, scale = cat_surf.vol_brainnet_fit_size(label > 0, big, np.eye(4))
    ml = (label > 0).sum() * 64 / 1000
    check("vol_brainnet_fit_size returns the factor and applies it",
          np.isclose(np.linalg.det(np.asarray(scaled)[:3, :3]), scale ** 3) and
          0.88 <= scale <= 1.05, f"{ml:.0f} ml, factor {scale}")

    bias = cat_surf.vol_bias_from_label(image, label, vx)
    wm = label == 3
    check("vol_bias_from_label makes white matter uniform",
          (image * bias)[wm].std() < 0.1 * image[wm].std())

    truth = image / field
    out, info = cat_surf.vol_segment_amap(truth / 100, label, vx)
    check("vol_segment_amap keeps a label map that is right",
          np.mean(np.round(out) == label) > 0.98 and len(info["mean"]) == 3)

    nmm = np.full(label.shape, 51, np.uint16)
    found = cat_surf.vol_noncortical_gm(label, nmm, vx) > 0
    film = (r >= 8) & (r < 9)
    check("vol_noncortical_gm finds the wall of the ventricle and not the cortex",
          found[film].mean() > 0.9 and not found[~film].any())
    check("... and nothing where the atlas has cortex",
          not cat_surf.vol_noncortical_gm(label, np.full_like(nmm, 101), vx).any())

    head = np.where((r >= 24) & (r < 25.5), 60, truth).astype(np.float32)
    rim, info = cat_surf.vol_dura_rim(head, np.where((r >= 24) & (r < 25.5), 1, label), vx)
    check("vol_dura_rim finds dura outside the CSF and spares tissue",
          rim[(r >= 24) & (r < 25.5)].mean() > 0.8 and not rim[label >= 2].any() and
          not info["skipped"] and np.isclose(info["ml"], rim.sum() / 1000), str(info))
    tube = (np.hypot(grid[0] - 25, grid[1]) < 2) & (np.abs(grid[2]) < 10)
    called_wm = np.where(tube, 3, label)
    las = np.where(tube, 1.3, label / 3)
    vessels, info = cat_surf.vol_vessels(las, called_wm, 0.5 * tube, vx)
    check("vol_vessels finds a bright tube labelled white matter and nothing else",
          vessels[tube].mean() > 0.9 and not vessels[~tube].any() and
          np.isclose(info["ml"], vessels.sum() / 1000) and info["wm_ml"] == info["ml"], str(info))
    check("arrays on different grids are refused",
          _raises(lambda: cat_surf.vol_dura_rim(head, label[1:], vx), ValueError) and
          _raises(lambda: cat_surf.vol_noncortical_gm(label, nmm[1:], vx), ValueError) and
          _raises(lambda: cat_surf.vol_vessels(las, label, tube[1:], vx), ValueError))
    spot = np.linalg.norm(grid - np.array([6.5, 0, 0])[:, None, None, None], axis=0) < 4
    called_wm = np.where(r < 18, 3, label)
    dark = np.where(spot, 0.7, called_wm / 3)
    prob, signal, ml = cat_surf.vol_lesions(dark, called_wm, np.ones_like(label), vx)
    check("vol_lesions finds a dark spot in white matter and nothing else",
          prob[spot].mean() > 0.6 and not prob[~spot].any() and
          np.isclose(ml, (prob > 0).sum() / 1000) and np.isnan(signal[r > 18]).all(), f"{ml} ml")
    check("... but not where there are none",
          not cat_surf.vol_lesions(dark, called_wm, np.ones_like(label), vx, exclude=spot)[0].any())

    noise = np.random.default_rng(1).normal(0, 1, label.shape)
    marks = [cat_surf.vol_image_qa(100 * label + sd * noise, label, np.eye(4)) for sd in (5, 25)]
    check("vol_image_qa rates a noisy image worse",
          marks[1]["NCR"]["mark"] > marks[0]["NCR"]["mark"] + 1 and
          marks[1]["IQR"]["value"] > marks[0]["IQR"]["value"] and
          marks[0]["res_RMS"] == {"value": 1.0, "mark": 2.0} and "grade" in marks[0]["SIQR"],
          str(marks))
    check("... and has no value where there is no brain",
          cat_surf.vol_image_qa(image, 0 * label, np.eye(4))["NCR"] == {"value": None, "mark": None})
    with tempfile.TemporaryDirectory() as folder:
        atlas = os.path.join(folder, "halves.nii")
        halves = np.ones(label.shape, np.uint8)
        halves[label.shape[0] // 2:] = 3
        _write_nifti(atlas, halves, np.eye(4))
        with open(os.path.join(folder, "halves.csv"), "w") as f:
            f.write("ROIid;ROIname\n3;Right half\n4;Nowhere\n")
        prob = np.stack([label == 2, label == 3, label == 1], axis=-1).astype(np.uint8) * 255
        iy = np.moveaxis(np.indices(label.shape, dtype=np.float32), 0, -1)
        regions = cat_surf.vol_region_volumes(atlas, prob, iy, np.eye(4), 0.001)
        check("vol_region_volumes lists every label once, by the table first",
              [(r["ROIid"], r["ROIname"]) for r in regions] == [(3, "Right half"), (1, "Region_1")])
        right = slice(label.shape[0] // 2, None)
        check("... with the volumes of its tissues",
              np.isclose(regions[0]["gmv_cm3"], (label[right] == 2).sum() / 1000) and
              np.isclose(regions[0]["wmv_cm3"], (label[right] == 3).sum() / 1000) and
              np.isclose(regions[1]["region_cm3"], (halves == 1).sum() / 1000), str(regions))
        check("a missing atlas is an error",
              _raises(lambda: cat_surf.vol_region_volumes(atlas + "x", prob, iy, np.eye(4), 1), OSError))


def test_segment_chain():
    section("vol_segment: arguments and callbacks (a whole run takes minutes)")
    image = np.ones((20, 22, 18), np.float32)
    templates = [np.full((9, 10, 9, 6), 1 / 6, np.float32)] * 5
    affine = np.eye(4)
    labels = np.zeros((9, 10, 9), np.uint8)
    labels[:4], labels[4:] = 2, 41

    steps = []

    def stop(name):
        steps.append(name)
        raise KeyError(name)

    def call(**options):
        return cat_surf.vol_segment(image, affine, templates, affine, **options)

    check("what the function called at every step raises ends the run and comes through",
          _raises(lambda: call(atlas=(labels, affine), guard=(labels, affine),
                               vessels=(labels, affine), lesions=(labels, affine), step=stop),
                  KeyError) and steps == ["affine registration"], str(steps))
    check("an atlas without its affine is refused",
          _raises(lambda: call(atlas=labels), ValueError))
    check("an atlas with one side only is refused",
          _raises(lambda: call(atlas=(np.minimum(labels, 2), affine)), RuntimeError))
    check("lesions without their atlas are refused", _raises(lambda: call(wmh=True), ValueError))
    check("four templates are refused",
          _raises(lambda: cat_surf.vol_segment(image, affine, templates[:4], affine), ValueError))
    check("lesions without the guard atlas are refused",
          _raises(lambda: call(atlas=(labels, affine), lesions=(labels, affine)), ValueError))


def main():
    print(f"cat_surf {cat_surf.__version__} — binding smoke test")
    for test in (test_api_surface, test_sheetness, test_oriented_filters,
                 test_open_ppm_sulci, test_marching_cubes_sulci_kwargs, test_sulcal_barrier,
                 test_barrier_gate_scales_with_thickness, test_barrier_reference,
                 test_surf_to_sphere_relax,
                 test_sphere_remove_folds,
                 test_sphere_map_check,
                 test_fix_self_intersect_reference, test_pbt_front_ends_agree,
                 test_option_no_ops,
                 test_surf_info, test_vol_calc, test_box_morph,
                 test_bspline_sample, test_vol_realign, test_vol_shoot,
                 test_vol_shoot_affine, test_vol_unified_seg,
                 test_bbreg_defaults,
                 test_bbreg_contrast_direction,
                 test_bbreg_per_vertex_lengths, test_vol2surf_equivolume,
                 test_resample_annot_formats, test_sanlm_repeatable, test_ornlm,
                 test_amap_rejects_bad_labels, test_missing_files_raise,
                 test_pbt_without_white_matter_raises,
                 test_hull_and_normalized_area,
                 test_las_partition_defaults, test_vol_las, test_vol_las_simple,
                 test_atlas_to_image, test_vol_partition,
                 test_vol_partition_resample, test_cli_vol_las,
                 test_cli_vol_partition, test_segment_stages, test_segment_chain, test_surface_qa,
                 test_surf_estimate_defaults, test_surf_estimate,
                 test_surf_estimate_options, test_cli_surf_estimate):
        try:
            test()
        except Exception:  # pragma: no cover
            print(f"  FAIL {test.__name__} raised:")
            traceback.print_exc()
            _failures.append(test.__name__)

    print()
    if _failures:
        print(f"FAILED ({len(_failures)}): {', '.join(_failures)}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
