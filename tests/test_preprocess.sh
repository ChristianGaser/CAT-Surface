#!/bin/sh
#
# scripts/CAT_Preprocess with stand-ins for the binaries, which note how they
# are called: the options of the segmentation with and without --networks, what
# AMAP means for the thickness, and what is refused before the first image.  Only
# a library that cannot be loaded is tried with the real CAT_VolSegment as well.
#
# SCRIPTS_DIR is the folder of the script, PROGS_DIR that of the tools (set by
# tests/Makefile.am).

SCRIPTS_DIR=${SCRIPTS_DIR:-../scripts}
PROGS_DIR=${PROGS_DIR:-../Progs}
command -v bash >/dev/null 2>&1 || exit 77

tmp=$(mktemp -d) && tmp=$(cd "$tmp" && pwd -P) || exit 99 # macOS: /var is a link
trap 'rm -rf "$tmp"' EXIT
n_fail=0
unset CAT_ONNXRUNTIME

fail()
{
    echo "FAIL: $*"
    cat "$tmp/log"
    n_fail=$((n_fail + 1))
}

# the binaries: a run without the image is the test of ONNX Runtime
mkdir -p "$tmp/bin" "$tmp/scripts"
cat > "$tmp/bin/CAT_VolSegment" <<'END'
#!/bin/sh
case $1 in
    -help) cat "$0.help"; exit 0 ;;
    -version) echo "CAT_VolSegment (CAT-Surface) 1.0"; exit 0 ;;
esac
amap=0
report=
args=$*
case " $* " in
    *" -label "*) ;;
    *) echo "CAT_VolSegment: at least one output is required" >&2; exit 1 ;;
esac
while [ $# -gt 0 ]; do
    case $1 in
        -amap) amap=1 ;;
        -report) report=$2 ;;
        -lh|-rh) echo map > "$2" ;;
        -onnxruntime) grep -q broken "$2" && { echo "Error: $2 could not be loaded: GLIBC" >&2; exit 1; } ;;
        */no-such-image.nii) echo "Error: cannot read $1" >&2; exit 1 ;;
    esac
    shift
done
echo "$args" >> "$CALLS"
echo "{\"amap\": {\"done\": $amap}}" > "$report"
END
printf -- '-regions\n-models\n' > "$tmp/bin/CAT_VolSegment.help"
cat > "$tmp/bin/CAT_SurfEstimate" <<'END'
#!/bin/sh
[ "$1" = -help ] && { echo "-report"; exit 0; }
echo "surface $*" >> "$CALLS"
END
# what the download would bring, as empty files
cat > "$tmp/fill" <<'END'
dir=$1
shift
for set in "$@"; do
    case $set in
        shooting_templates)
            t=$dir/templates_MNI152NLin2009cAsym
            mkdir -p "$t" && : > "$t/Template_0_GS.nii.gz" && : > "$t/IBSR.nii.gz" &&
                : > "$t/Neuromorphometrics.nii.gz" && : > "$t/cat_angiogram.nii.gz" &&
                : > "$t/CoBra.nii.gz" ;;
        templates_volumes)
            t=$dir/templates_MNI152NLin2009cAsym
            mkdir -p "$t" && : > "$t/cat_wmh.nii.gz" ;;
        networks_onnx)
            mkdir -p "$dir/$set" || exit 1
            for n in brain_extraction_bbox brain_extraction segmentation; do
                : > "$dir/$set/${n}_model.onnx"
            done
            i=0
            while [ $i -lt 18 ]; do
                : > "$dir/$set/segmentation_patch_${i}_model.onnx"
                i=$((i + 1))
            done ;;
        onnxruntime)
            for s in Linux LinuxARM64 MacOS Windows; do
                mkdir -p "$dir/$set/$s" && : > "$dir/$set/$s/libonnxruntime.so" &&
                    : > "$dir/$set/$s/libonnxruntime.dylib" && : > "$dir/$set/$s/onnxruntime.dll"
            done ;;
    esac
done
END
cp "$SCRIPTS_DIR"/CAT_Preprocess "$SCRIPTS_DIR"/progress_bar_multi.sh "$tmp/scripts/" || exit 99
# notes the sets it is asked for
cat > "$tmp/scripts/CAT_DownloadTemplates" <<'END'
#!/bin/sh
dir=$2
shift 2
echo "$*" > "$SETS"
sh "$FILL" "$dir" "$@"
END
chmod +x "$tmp"/bin/* "$tmp/scripts/CAT_DownloadTemplates"
: > "$tmp/sub.nii"
CALLS=$tmp/calls
SETS=$tmp/sets
FILL=$tmp/fill
export CALLS SETS FILL

# segmentation and surfaces without the sphere, whose templates are not needed
run()
{
    rm -f "$CALLS" "$SETS"
    bash "$tmp/scripts/CAT_Preprocess" --bin-dir "$tmp/bin" --out-dir "$tmp/out" --no-sphere-reg \
        "$@" "$tmp/sub.nii" > "$tmp/log" 2>&1
}

has()
{
    grep -q -- "$1" "$CALLS" 2>/dev/null
}

templates="shooting_templates atlases_volumes templates_surfaces_32k atlases_surfaces_32k"

run || fail "default: exit status $?"
[ "$(cat "$SETS")" = "$templates" ] || fail "default: other sets downloaded"
has "-amap" && ! has "-models" || fail "default is not the unified segmentation with AMAP"
has "surface .*-amap" || fail "surfaces do not know of AMAP"

has "-vessels $tmp/data/.*cat_angiogram.nii.gz" || fail "the vessel atlas is not given"

# a folder from before the vessel atlas gets it, and nothing else in it changes
mni=templates_MNI152NLin2009cAsym
rm "$tmp/data/$mni/cat_angiogram.nii.gz"
echo mine > "$tmp/data/$mni/Template_0_GS.nii.gz"
run --no-vessel && ! has "-vessels" && has "surface .*-no-vessel" || fail "--no-vessel"
[ ! -e "$SETS" ] && ! grep -q "cat_angiogram" "$tmp/log" || fail "the vessel atlas is missed without need"
(FILL=$tmp/none; export FILL; run) && ! has "-vessels" || fail "stopped by a failed download of the vessel atlas"
grep -q "CAT_DownloadTemplates --data-dir $tmp/data shooting_templates gets it" "$tmp/log" ||
    fail "no word on how to get the vessel atlas"
run && has "-vessels $tmp/data/.*cat_angiogram.nii.gz" || fail "the vessel atlas is not fetched"
[ "$(cat "$SETS")" = shooting_templates ] || fail "other sets downloaded for the vessel atlas"
[ "$(cat "$tmp/data/$mni/Template_0_GS.nii.gz")" = mine ] || fail "a template was replaced"
[ "$(find "$tmp/data/$mni" -name "cat_angiogram*" | wc -l)" -eq 1 ] || fail "a copy of the vessel atlas is left"
run && [ ! -e "$SETS" ] || fail "the vessel atlas is fetched again"
# also if the default folder is given by its name
rm "$tmp/data/$mni/cat_angiogram.nii.gz"
(cd "$tmp" && run --data-dir ./data/) && has "-vessels $tmp/data/.*cat_angiogram.nii.gz" ||
    fail "--data-dir with the default folder: the vessel atlas is not fetched"

run && has "-region-atlases $tmp/data/$mni/Neuromorphometrics.nii.gz,$tmp/data/$mni/CoBra.nii.gz -regions $tmp/out/label/ROI_sub.json" ||
    fail "regions of the default atlases"
run --atlas "'cobra'" && has "-region-atlases $tmp/data/$mni/[Cc]o[Bb]ra.nii.gz -regions" ||
    fail "an atlas as T1Prep writes it"
run --no-atlas && ! has "-region" || fail "--no-atlas"
run --fast && ! has "-region" || fail "--fast measures regions"
run --atlas none-such && fail "an unknown atlas is accepted"

has "-wmh" && fail "lesions are looked for without --lesions"
run --lesions || fail "--lesions: exit status $?"
[ "$(cat "$SETS")" = "$templates templates_volumes" ] || fail "--lesions: other sets downloaded"
has "-lesions $tmp/data/.*cat_wmh.nii.gz -wmh $tmp/out/mri/p4sub.nii" || fail "--lesions"
run --no-surf && has "-atlas" && has "-vessels" && ! has " -lh" ||
    fail "the label map depends on whether surfaces follow"

# without the segmentation its options are named, and the atlas of the lesions is not fetched
run --hemi || fail "--hemi: exit status $?"
: > "$tmp/data/templates.tsv" # with its manifest the folder is held against the release
run --no-seg --lesions --rp --atlas CoBra --threads 2 || fail "--no-seg: exit status $?"
has "surface" && ! has "-report .*CATseg" || fail "--no-seg segments"
grep -q "without effect.*: --lesions --rp --atlas --threads$" "$tmp/log" ||
    fail "--no-seg: options without effect are not named"
[ "$(cat "$SETS")" = "$templates" ] || fail "--no-seg --lesions downloads their atlas"
rm "$tmp/data/templates.tsv"
run --no-seg --fast && ! grep -q "without effect" "$tmp/log" || fail "--no-seg warns without need"

for v in 0 0.0 .0 0. 00 -1; do
    run --min-memory $v && fail "--min-memory $v accepted"
    grep -q "min-memory needs a positive number" "$tmp/log" || fail "--min-memory $v: another error"
done
for v in 0.5 10 6.0; do
    run --min-memory $v || fail "--min-memory $v refused"
done

run --networks || fail "--networks: exit status $?"
[ "$(cat "$SETS")" = "networks_onnx onnxruntime" ] || fail "--networks: other sets downloaded"
has "-models $tmp/data/networks_onnx -onnxruntime $tmp/data/onnxruntime/" ||
    fail "networks or library not given"
has "-amap" && fail "AMAP is on with the networks"
has "^surface" || fail "no surfaces with the networks"

run --networks --amap || fail "--networks --amap: exit status $?"
has "-models .*-amap" && has "surface .*-amap" || fail "--networks --amap without AMAP"
run --amap --networks && has "-models .*-amap" || fail "the order of the options matters"
run --no-amap && ! has "-amap" && ! has "-models" || fail "--no-amap"

# a library of the user, or beside the binaries, comes first
: > "$tmp/mine"
(CAT_ONNXRUNTIME=$tmp/mine; export CAT_ONNXRUNTIME; run --networks) && ! has "-onnxruntime" || fail "CAT_ONNXRUNTIME ignored"
touch "$tmp/bin/libonnxruntime.so" "$tmp/bin/libonnxruntime.dylib" "$tmp/bin/onnxruntime.dll"
run --networks && ! has "-onnxruntime" || fail "library beside the binaries ignored"
rm "$tmp/bin/libonnxruntime.so" "$tmp/bin/libonnxruntime.dylib" "$tmp/bin/onnxruntime.dll"

# refused before the first image, and nothing is written to a folder that was given
run --networks --no-seg && fail "--networks without segmentation accepted"
sh "$FILL" "$tmp/given" shooting_templates
run --data-dir "$tmp/given" || fail "--data-dir without networks: exit status $?"
rm "$tmp/given/$mni/cat_angiogram.nii.gz"
run --data-dir "$tmp/given" && ! has "-vessels" && [ ! -e "$SETS" ] ||
    fail "download of the vessel atlas into a given folder"
grep -q "CAT_DownloadTemplates --data-dir $tmp/given shooting_templates gets it" "$tmp/log" ||
    fail "no word on how to get the vessel atlas into a given folder"
run --networks --data-dir "$tmp/given" && fail "missing networks accepted"
grep -q "segmentation_patch_17_model.onnx" "$tmp/log" || fail "a missing network is not named"
grep -q "CAT_DownloadTemplates --data-dir $tmp/given networks_onnx onnxruntime" "$tmp/log" ||
    fail "no word on how to get them"
[ ! -e "$SETS" ] && [ ! -e "$tmp/given/networks_onnx" ] || fail "download into a given folder"
sh "$FILL" "$tmp/given" networks_onnx onnxruntime
for lib in "$tmp"/given/onnxruntime/*/*; do echo broken > "$lib"; done
run --networks --data-dir "$tmp/given" && fail "a library that cannot be loaded accepted"
grep -q "cannot run here.*GLIBC" "$tmp/log" || fail "no word on why the library fails"
[ ! -e "$CALLS" ] || fail "an image was started without a library"
if [ -x "$PROGS_DIR/CAT_VolSegment" ]; then
    run --networks --data-dir "$tmp/given" --bin-dir "$PROGS_DIR" &&
        fail "CAT_VolSegment ran without a library"
    grep -q "cannot run here.*could not be loaded" "$tmp/log" ||
        fail "the real CAT_VolSegment was not asked for the library"
fi
echo "-regions" > "$tmp/bin/CAT_VolSegment.help"
run --networks && fail "a binary without networks accepted"
run || fail "a binary without networks refused for the unified segmentation"

[ $n_fail -eq 0 ] && echo "CAT_Preprocess: all checks passed"
[ $n_fail -eq 0 ]
