#!/bin/sh
#
# What the segmentation tools make of their files, where the library functions
# alone do not show it: CAT_VolShoot tests its outputs before the work, refuses
# maps that lie on another grid and takes a folder with _0_ in its name for no
# series; CAT_VolUnifiedSeg finds CAT's templates beside a six-class series also
# if all five of that are named.
#
# PROGS_DIR is the build directory of the tools (set by tests/Makefile.am).

PROGS_DIR=${PROGS_DIR:-../Progs}
[ -x "$PROGS_DIR/CAT_VolShoot" ] && [ -x "$PROGS_DIR/CAT_VolUnifiedSeg" ] || exit 77
tmp=$(mktemp -d) || exit 99
trap 'rm -rf "$tmp"' EXIT
PROGS_DIR=$(cd "$PROGS_DIR" && pwd)
cd "$tmp" || exit 99
n_fail=0

fail()
{
    echo "FAIL: $*"
    cat log
    n_fail=$((n_fail + 1))
}

zeros() # bytes
{
    dd if=/dev/zero bs="$1" count=1 2>/dev/null
}

# <file> <volumes> [flipped]: 8 x 8 x 8 voxels of 4 mm with 0 everywhere, in
# single precision, and a display range up to 4095
nifti()
{
    sign=100 first=301 # 4 and -12 mm
    [ -z "$3" ] || { sign=300 first=101; }
    {
        printf '\134\001\000\000' # the size of the header
        zeros 36
        printf "\\004\\000\\010\\000\\010\\000\\010\\000\\00$2\\000\\001\\000\\001\\000\\001\\000"
        zeros 14
        printf '\020\000\040\000\000\000' # float
        printf '\000\000\200\077\000\000\200\100\000\000\200\100\000\000\200\100'
        zeros 16
        printf '\000\000\260\103\000\000\200\077'
        zeros 8
        printf '\000\360\177\105' # cal_max
        zeros 126
        printf '\001\000' # sform
        zeros 24
        printf "\\000\\000\\200\\$sign"
        zeros 8
        printf "\\000\\000\\100\\$first"
        zeros 4
        printf '\000\000\200\100'
        zeros 4
        printf '\000\000\100\301'
        zeros 8
        printf '\000\000\200\100\000\000\100\301'
        zeros 16
        printf 'n+1\000'
        zeros $((4 + 2048 * $2))
    } > "$1"
}

run()
{
    tool=$1
    shift
    "$PROGS_DIR/$tool" "$@" > log 2>&1
}

mkdir study_0_x
nifti gm.nii 1
nifti wm.nii 1
nifti flipped.nii 1 flipped
nifti study_0_x/Final.nii 2
for k in 0 1 2 3 4; do
    nifti "Template_${k}_GS_6class.nii" 6
    nifti "Template_${k}_GS.nii" 2
done

# one template in a folder whose name holds _0_: the final level of no series
run CAT_VolShoot -nits 5 -y y.nii -iy iy.nii -jac jac.nii gm.nii wm.nii study_0_x/Final.nii ||
    fail "a folder with _0_ in its name"
for f in y.nii iy.nii jac.nii; do
    [ -s "$f" ] || { fail "$f is not written"; continue; }
    [ "$(dd if="$f" bs=1 skip=124 count=4 2>/dev/null | od -An -tx1 | tr -d ' ')" = 00000000 ] ||
        fail "$f has the display range of its input"
done

# a label image on templates coarser than -lowres, whose first grids are finer
# than that of the templates (the sanitizer job sees what lies beyond a buffer)
run CAT_VolShoot -nits 5 -y y.nii -iy iy.nii -jac jac.nii -lesion wm.nii -label gm.nii study_0_x/Final.nii ||
    fail "a label image on coarse templates"

# outputs are tested before the work
for option in -y -iy -jac; do
    run CAT_VolShoot $option missing/x.nii gm.nii wm.nii study_0_x/Final.nii &&
        fail "$option into a missing folder: exit status 0"
    grep -q "missing/x.nii" log || fail "$option into a missing folder is not named"
    grep -q "Error reading" log && fail "$option is tested after reading"
done
run CAT_VolShoot -y missing/x.nii none.nii none.nii none.nii && fail "no inputs: exit status 0"
grep -q "missing/x.nii" log || fail "the output is not tested first"

# as many voxels, but elsewhere
run CAT_VolShoot -y y.nii gm.nii flipped.nii study_0_x/Final.nii && fail "a flipped WM map is accepted"
grep -q "flipped.nii is not on the grid of gm.nii" log || fail "the flipped map is not named"
run CAT_VolShoot -y y.nii -lesion flipped.nii gm.nii wm.nii study_0_x/Final.nii &&
    fail "a flipped lesion mask is accepted"

# the deformation templates, which are read before the segmentation of no data fails
run CAT_VolUnifiedSeg -verbose -y y.nii gm.nii Template_0_GS_6class.nii
grep -q "deformation template level 0: Template_0_GS.nii" log || fail "no CAT series beside one name"
run CAT_VolUnifiedSeg -verbose -y y.nii gm.nii Template_[0-4]_GS_6class.nii
grep -q "deformation template level 0: Template_0_GS.nii" log || fail "no CAT series beside five names"

[ $n_fail -eq 0 ] && echo "files of the segmentation tools: all checks passed"
[ $n_fail -eq 0 ]
