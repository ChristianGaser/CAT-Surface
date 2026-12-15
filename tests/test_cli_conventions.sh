#!/bin/sh
#
# Every CAT_* tool follows the command-line conventions of CAT_ArgvCheck.h:
#
#   no arguments         usage on stderr, exit 1, a pointer to -help if the
#                        tool has options
#   -help, -h, --help    full help on stdout, exit 0
#   -version             "NAME (CAT-Surface) VERSION" on stdout, exit 0
#   an unknown option    "NAME: unrecognized option", the usage line and a
#                        pointer to -help on stderr, exit 1
#
# PROGS_DIR is the build directory of the tools (set by tests/Makefile.am).

PROGS_DIR=${PROGS_DIR:-../Progs}
tmp=${TMPDIR:-/tmp}/test_cli_conventions.$$
mkdir -p "$tmp" || exit 99
trap 'rm -rf "$tmp"' EXIT
out=$tmp/out
err=$tmp/err

n_tools=0
n_fail=0

fail()
{
    echo "FAIL $name: $*"
    failed=1
}

for bin in "$PROGS_DIR"/CAT_*; do
    case $bin in
        *.o|*.obj|*_ui|*.c) continue ;;
    esac
    [ -f "$bin" ] && [ -x "$bin" ] || continue
    name=$(basename "$bin" .exe)
    n_tools=$((n_tools + 1))
    failed=0

    # no arguments
    "$bin" > "$out" 2> "$err" < /dev/null
    rc=$?
    [ $rc -eq 1 ] || fail "no arguments: exit status $rc instead of 1"
    [ -s "$out" ] && fail "no arguments: output on stdout"
    head -n 1 "$err" | grep -q "^Usage: $name\( \|\$\)" ||
        fail "no arguments: stderr does not start with 'Usage: $name'"

    # -help, -h (unless the tool has an option -h itself), --help
    "$bin" -help > "$out" 2> "$err" < /dev/null
    rc=$?
    [ $rc -eq 0 ] || fail "-help: exit status $rc instead of 0"
    [ -s "$err" ] && fail "-help: output on stderr"
    head -n 1 "$out" | grep -q "^Usage: $name\( \|\$\)" ||
        fail "-help: stdout does not start with 'Usage: $name'"
    grep -q "^General options:" "$out" || fail "-help: no general options"
    awk 'length > 79 && !/^Usage:/ && !/^   or:/' "$out" | grep -q . &&
        fail "-help: lines longer than 79 columns"
    grep -q "[[:space:]]\$" "$out" && fail "-help: trailing white space"

    if sed '/^General options:/,$d' "$out" | grep -q "^  -"; then
        "$bin" > "$out.brief" 2> "$err" < /dev/null
        tail -n 1 "$err" | grep -q "^Run '$name -help' to list all options.\$" ||
            fail "no arguments: no pointer to -help"
    fi

    helps="--help"
    grep -q "^  -h, -help, --help" "$out" && helps="-h --help"
    for h in $helps; do
        "$bin" $h > "$out.$h" 2> "$err" < /dev/null
        rc=$?
        [ $rc -eq 0 ] || fail "$h: exit status $rc instead of 0"
        cmp -s "$out" "$out.$h" || fail "$h: differs from -help"
    done

    # -version
    "$bin" -version > "$out" 2> "$err" < /dev/null
    rc=$?
    [ $rc -eq 0 ] || fail "-version: exit status $rc instead of 0"
    grep -q "^$name (CAT-Surface) " "$out" || fail "-version: no version line"

    # an unknown option
    "$bin" -no-such-option a b c d > "$out" 2> "$err" < /dev/null
    rc=$?
    [ $rc -eq 1 ] || fail "unknown option: exit status $rc instead of 1"
    grep -q "^$name: unrecognized option \"-no-such-option\"" "$err" ||
        fail "unknown option: no message"
    grep -q "^Usage: $name" "$err" || fail "unknown option: no usage line"
    tail -n 1 "$err" | grep -q "^Run '$name -help' for more information.\$" ||
        fail "unknown option: no pointer to -help"

    [ $failed -eq 0 ] || n_fail=$((n_fail + 1))
done

if [ $n_tools -eq 0 ]; then
    echo "no CAT_* tools found in $PROGS_DIR"
    exit 99
fi
echo "$n_tools tools checked, $n_fail failed"
[ $n_fail -eq 0 ]
