#!/bin/sh
#
# scripts/CAT_DownloadTemplates against a small release in a folder: it gets
# the sets asked for, leaves complete ones alone, repairs damaged files, and
# keeps nothing of an archive or a manifest that is not the pinned one.  The
# networks come from a release of their own, needed only when they are asked for.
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

# the script, made for these releases
script=$tmp/bin/scripts/CAT_DownloadTemplates
sed -e "s/^templates_sha256=.*/templates_sha256=$(sha "$tmp/release/templates.tsv")/" \
    -e "s/^networks_sha256=.*/networks_sha256=$(sha "$tmp/netrelease/networks.tsv")/" \
    -e 's/^default_sets=.*/default_sets="one $networks_set"/' \
    "$SCRIPTS_DIR/CAT_DownloadTemplates" > "$script"
data=$tmp/bin/data
CAT_TEMPLATE_URL=file://$tmp/release
CAT_NETWORKS_URL=file://$tmp/netrelease
export CAT_TEMPLATE_URL CAT_NETWORKS_URL

run()
{
    bash "$script" "$@" > "$tmp/log" 2>&1
}

run || fail "default sets: exit status $?"
cmp -s "$tmp/src/one/a b.txt" "$data/one/a b.txt" || fail "default set not there"
[ -f "$data/LICENSE" ] || fail "terms not there"
[ ! -e "$data/two" ] || fail "a set nobody asked for"
cmp -s "$tmp/src/$net/model.onnx" "$data/$net/model.onnx" || fail "networks not there"

run --list || fail "--list: exit status $?"
for set in one two $net; do
    grep -q " $set " "$tmp/log" || fail "--list without $set"
done

rm "$data/$net/model.onnx"
run --all && cmp -s "$tmp/src/two/c.txt" "$data/two/c.txt" || fail "--all"
cmp -s "$tmp/src/$net/model.onnx" "$data/$net/model.onnx" || fail "--all without the networks"

echo damaged > "$data/one/a b.txt"
run && cmp -s "$tmp/src/one/a b.txt" "$data/one/a b.txt" || fail "damaged file not replaced"

mv "$tmp/release" "$tmp/gone"
mv "$tmp/netrelease" "$tmp/netgone"
run --all || fail "complete sets need the network"
rm "$data/two/c.txt"
run two && fail "no release, but exit status 0"
mv "$tmp/gone" "$tmp/release"

# either release alone
run --data-dir "$tmp/t" one || fail "templates need the release of the networks"
[ ! -e "$tmp/t/$net" ] && [ ! -e "$tmp/t/networks.tsv" ] || fail "networks nobody asked for"
rm "$data/$net/model.onnx"
run && fail "no networks, but exit status 0"
mv "$tmp/netgone" "$tmp/netrelease"
mv "$tmp/release" "$tmp/gone"
run --data-dir "$tmp/n" $net || fail "networks need the release of the templates"
[ -f "$tmp/n/$net/model.onnx" ] && [ ! -e "$tmp/n/templates.tsv" ] || fail "networks alone"
mv "$tmp/gone" "$tmp/release"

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

# CAT_Preprocess asks for the default sets but the networks, which it has no use for
used=$(sed -n 's/^data_sets=(\(.*\))$/\1/p' "$SCRIPTS_DIR/CAT_Preprocess")
default=$(sed -n 's/^default_sets="\(.*\) $networks_set"$/\1/p' "$SCRIPTS_DIR/CAT_DownloadTemplates")
[ -n "$used" ] && [ "$used" = "$default" ] || fail "CAT_Preprocess asks for other sets"

[ $n_fail -eq 0 ] && echo "CAT_DownloadTemplates: all checks passed"
[ $n_fail -eq 0 ]
