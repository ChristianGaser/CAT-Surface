#!/bin/sh
#
# scripts/CAT_DownloadTemplates against a small release in a folder: it gets
# the sets asked for, leaves complete ones alone, repairs damaged files, and
# keeps nothing of an archive or a manifest that is not the pinned one.  The
# networks and ONNX Runtime come from releases of their own, needed only when
# they are asked for.
#
# SCRIPTS_DIR is the folder of the script (set by tests/Makefile.am).

SCRIPTS_DIR=${SCRIPTS_DIR:-../scripts}
command -v curl >/dev/null 2>&1 && command -v bash >/dev/null 2>&1 || exit 77

tmp=$(mktemp -d) || exit 99
trap 'rm -rf "$tmp"' EXIT
n_fail=0

fail()
{
    echo "FAIL: $*"
    cat "$tmp/log"
    n_fail=$((n_fail + 1))
}

sha()
{
    if command -v sha256sum >/dev/null 2>&1; then sha256sum; else shasum -a 256; fi < "$1" |
        cut -d ' ' -f 1
}

# a release with two sets
mkdir -p "$tmp/release" "$tmp/src/one" "$tmp/src/two" "$tmp/bin/scripts"
echo "first file" > "$tmp/src/one/a b.txt"
echo "second file" > "$tmp/src/two/c.txt"
echo "terms" > "$tmp/src/LICENSE"
{
    echo "# manifest"
    for set in one two; do
        (cd "$tmp/src" && tar -czf "$tmp/release/$set.tar.gz" LICENSE $set)
        printf 'archive\t%s\t%s\t%s.tar.gz\n' "$(sha "$tmp/release/$set.tar.gz")" 1000 $set
    done
    printf 'file\t%s\t11\tone.tar.gz\tone/a b.txt\n' "$(sha "$tmp/src/one/a b.txt")"
    printf 'file\t%s\t12\ttwo.tar.gz\ttwo/c.txt\n' "$(sha "$tmp/src/two/c.txt")"
} > "$tmp/release/templates.tsv"

# and one with the networks
net=networks_onnx
mkdir -p "$tmp/netrelease" "$tmp/src/$net"
echo "network" > "$tmp/src/$net/model.onnx"
(cd "$tmp/src" && tar -czf "$tmp/netrelease/$net.tar.gz" $net)
{
    printf 'archive\t%s\t%s\t%s.tar.gz\n' "$(sha "$tmp/netrelease/$net.tar.gz")" 1000 $net
    printf 'file\t%s\t8\t%s.tar.gz\t%s/model.onnx\n' "$(sha "$tmp/src/$net/model.onnx")" $net $net
} > "$tmp/netrelease/networks.tsv"

# and one of ONNX Runtime, the same archive for every system
rt=onnxruntime
mkdir -p "$tmp/rtrelease" "$tmp/src/ort-1/lib"
echo "library" > "$tmp/src/ort-1/lib/libort.1"
echo "symbols" > "$tmp/src/ort-1/lib/symbols"
echo "terms" > "$tmp/src/ort-1/LICENSE"
echo "notices" > "$tmp/src/ort-1/ThirdPartyNotices.txt"
(cd "$tmp/src" && tar -czf "$tmp/rtrelease/ort-1.tgz" ort-1)
table="ort-1.tgz 1000 $(sha "$tmp/rtrelease/ort-1.tgz") ort-1/lib/libort.1 $(sha "$tmp/src/ort-1/lib/libort.1")"

# the script, made for these releases
script=$tmp/bin/scripts/CAT_DownloadTemplates
sed -e "s/^templates_sha256=.*/templates_sha256=$(sha "$tmp/release/templates.tsv")/" \
    -e "s/^networks_sha256=.*/networks_sha256=$(sha "$tmp/netrelease/networks.tsv")/" \
    -e "s|^\\([A-Z][A-Za-z0-9]*\\) onnxruntime-[^\"]*|\\1 $table|" \
    -e 's/^default_sets=.*/default_sets="one $networks_set $runtime_set"/' \
    "$SCRIPTS_DIR/CAT_DownloadTemplates" > "$script"
data=$tmp/bin/data
CAT_TEMPLATE_URL=file://$tmp/release
CAT_NETWORKS_URL=file://$tmp/netrelease
CAT_ONNXRUNTIME_URL=file://$tmp/rtrelease
export CAT_TEMPLATE_URL CAT_NETWORKS_URL CAT_ONNXRUNTIME_URL

run()
{
    bash "$script" "$@" > "$tmp/log" 2>&1
}

run || fail "default sets: exit status $?"
cmp -s "$tmp/src/one/a b.txt" "$data/one/a b.txt" || fail "default set not there"
[ -f "$data/LICENSE" ] || fail "terms not there"
[ ! -e "$data/two" ] || fail "a set nobody asked for"
cmp -s "$tmp/src/$net/model.onnx" "$data/$net/model.onnx" || fail "networks not there"
lib=$(find "$data/$rt" -name "*onnxruntime.*")
[ -n "$lib" ] && cmp -s "$tmp/src/ort-1/lib/libort.1" "$lib" || fail "ONNX Runtime not there"
grep -q "$lib\$" "$tmp/log" || fail "no word on where ONNX Runtime is"
[ "$(find "$data/$rt" -type f | wc -l)" -eq 3 ] || fail "ONNX Runtime without its license or with more"

# the sha256sum of macOS computes sums, but does not check a list from a pipe
mkdir "$tmp/macos"
cat > "$tmp/macos/sha256sum" <<END
#!/bin/sh
case " \$* " in *" -c "*) exit 1 ;; esac
PATH=$PATH
$(command -v sha256sum || echo "shasum -a 256") "\$@"
END
chmod +x "$tmp/macos/sha256sum"
(PATH=$tmp/macos:$PATH; run --data-dir "$tmp/m") && cmp -s "$tmp/src/one/a b.txt" "$tmp/m/one/a b.txt" ||
    fail "needs a sha256sum that checks a list from a pipe"

run --list || fail "--list: exit status $?"
for set in one two $net $rt; do
    grep -q " $set " "$tmp/log" || fail "--list without $set"
done

rm "$data/$net/model.onnx"
run --all && cmp -s "$tmp/src/two/c.txt" "$data/two/c.txt" || fail "--all"
cmp -s "$tmp/src/$net/model.onnx" "$data/$net/model.onnx" || fail "--all without the networks"

echo damaged > "$data/one/a b.txt"
run && cmp -s "$tmp/src/one/a b.txt" "$data/one/a b.txt" || fail "damaged file not replaced"

mv "$tmp/release" "$tmp/gone"
mv "$tmp/netrelease" "$tmp/netgone"
mv "$tmp/rtrelease" "$tmp/rtgone"
run --all || fail "complete sets need the network"

# a complete folder may be read-only; root could write to it all the same
chmod -R a-w "$data"
if [ "$(id -u)" -ne 0 ]; then
    run --all || fail "a complete folder has to be writable"
elif command -v setpriv >/dev/null 2>&1; then
    chmod a+rx "$tmp"
    setpriv --reuid=65534 --regid=65534 --clear-groups bash "$script" --all > "$tmp/log" 2>&1 ||
        fail "a complete folder has to be writable"
fi
chmod -R u+w "$data"

rm "$data/two/c.txt"
run two && fail "no release, but exit status 0"
mv "$tmp/gone" "$tmp/release"

# either release alone
run --data-dir "$tmp/t" one || fail "templates need the release of the networks"
[ ! -e "$tmp/t/$net" ] && [ ! -e "$tmp/t/networks.tsv" ] && [ ! -e "$tmp/t/$rt" ] ||
    fail "networks nobody asked for"
rm "$data/$net/model.onnx"
run && fail "no networks, but exit status 0"
mv "$tmp/netgone" "$tmp/netrelease"
mv "$tmp/release" "$tmp/gone"
run --data-dir "$tmp/n" $net || fail "networks need the release of the templates"
[ -f "$tmp/n/$net/model.onnx" ] && [ ! -e "$tmp/n/templates.tsv" ] || fail "networks alone"
mv "$tmp/gone" "$tmp/release"
echo damaged > "$lib"
run $rt && fail "no ONNX Runtime, but exit status 0"
mv "$tmp/rtgone" "$tmp/rtrelease"
run $rt && cmp -s "$tmp/src/ort-1/lib/libort.1" "$lib" || fail "damaged library not replaced"

# a system without ONNX Runtime gets the rest, unless it asks for it by name
mkdir "$tmp/other_system"
printf '#!/bin/sh\necho Other\n' > "$tmp/other_system/uname"
chmod +x "$tmp/other_system/uname"
(PATH=$tmp/other_system:$PATH; run --data-dir "$tmp/o") && [ -f "$tmp/o/$net/model.onnx" ] ||
    fail "nothing for a system without ONNX Runtime"
(PATH=$tmp/other_system:$PATH; run --data-dir "$tmp/o" $rt) && fail "no library, but exit status 0"

echo more >> "$tmp/rtrelease/ort-1.tgz"
rm "$lib"
run $rt && fail "changed archive of ONNX Runtime accepted"
grep -q "ort-1.tgz is damaged or not that of" "$tmp/log" || fail "archive of ONNX Runtime not checked"
[ ! -e "$lib" ] || fail "library of a changed archive kept"

echo more >> "$tmp/release/two.tar.gz"
run two && fail "changed archive accepted"
[ ! -e "$data/two/c.txt" ] || fail "file of a changed archive kept"
echo more >> "$tmp/release/templates.tsv"
run --data-dir "$tmp/other" && fail "changed manifest accepted"
[ ! -e "$tmp/other/templates.tsv" ] || fail "changed manifest kept"

echo more >> "$tmp/netrelease/$net.tar.gz"
run $net && fail "changed archive of the networks accepted"
[ ! -e "$data/$net/model.onnx" ] || fail "network of a changed archive kept"
echo more >> "$tmp/netrelease/networks.tsv"
run --data-dir "$tmp/other" $net && fail "changed manifest of the networks accepted"
[ ! -e "$tmp/other/networks.tsv" ] || fail "changed manifest of the networks kept"

run nonsense && fail "unknown set accepted"
[ -z "$(find "$tmp/bin" "$tmp/other" -name '.download*')" ] || fail "temporary folder left"

# CAT_Preprocess asks for the default sets but the networks and what runs them,
# which it needs with --networks only
used=$(sed -n 's/^data_sets=(\(.*\))$/\1/p' "$SCRIPTS_DIR/CAT_Preprocess")
default=$(sed -n 's/^default_sets="\(.*\) $networks_set $runtime_set"$/\1/p' "$SCRIPTS_DIR/CAT_DownloadTemplates")
[ -n "$used" ] && [ "$used" = "$default" ] || fail "CAT_Preprocess asks for other sets"

# ... and looks for ONNX Runtime where the script puts it
# shellcheck disable=SC2034,SC2154 # read and set by the functions of CAT_Preprocess
place=$(eval "$(sed -n '/^get_system()/,/^}/p; /^find_runtime()/,/^}/p' "$SCRIPTS_DIR/CAT_Preprocess")"
    unset CAT_ONNXRUNTIME; bin_dir=/none data_dir=$data; get_system; find_runtime; echo "$runtime")
[ "$place" = "$lib" ] || fail "CAT_Preprocess looks for ONNX Runtime in '$place', not '$lib'"

[ $n_fail -eq 0 ] && echo "CAT_DownloadTemplates: all checks passed"
[ $n_fail -eq 0 ]
