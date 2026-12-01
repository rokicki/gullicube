#!/usr/bin/env bash
# Reproducibility regression test: the same N, scramble, options and --seed must
# give the same solution at every thread count.  Each case is solved at several
# -t values; the solution lines (-o) are compared, and each solve must pass the
# independent sticker-simulator check (--verify).
#
#   test/repro.sh [path/to/gullicube]       (default: ./gullicube)
#
# Takes a few minutes; the default-effort case runs a full effort schedule
# (about 10 reference seconds of work) per thread count.
set -u
bin=${1:-./gullicube}
[ -x "$bin" ] || { echo "no executable $bin (run make first)"; exit 2; }
ncpu=$( (nproc || sysctl -n hw.ncpu) 2>/dev/null ); ncpu=${ncpu:-4}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0

# case name | gullicube arguments | thread counts ("all" = default -t)
cases=(
  "frame-free even|16 -R --seed 7 -b 4|1 3 all"
  "frame-free odd|17 -R --seed 11 -b 4|1 3 all"
  "frame-kept|20 -R --seed 5 -b 8 --framewings|1 3 all"
  "default effort|12 -R --seed 3|2 all"
)

for c in "${cases[@]}"; do
  IFS='|' read -r name args threads <<< "$c"
  ref=""; bad=0
  for t in $threads; do
    out="$tmp/out.$t"
    topt=(); [ "$t" = all ] || topt=(-t "$t")
    # shellcheck disable=SC2086  # $args is a list of arguments
    "$bin" $args -o --verify ${topt[@]+"${topt[@]}"} > "$out" 2>&1
    grep '^ [^ ]' "$out" > "$out.sol"
    if [ ! -s "$out.sol" ] || ! grep -q 'sticker-simulator check: SOLVED' "$out"; then
      echo "FAIL  $name (-t $t): no verified solution"; tail -5 "$out"; bad=1; continue
    fi
    moves=$(grep -o 'TOTAL *[0-9]*' "$out" | grep -o '[0-9]*$')
    if [ -z "$ref" ]; then
      ref="$out.sol"; refmoves=$moves; reft=$t
    elif ! cmp -s "$ref" "$out.sol"; then
      echo "FAIL  $name: -t $t gives $moves moves, -t $reft gave $refmoves (solutions differ)"
      bad=1
    fi
  done
  if [ $bad = 1 ]; then fail=1; continue; fi
  echo "ok    $name: $refmoves moves at -t ${threads// /, } (all cores = $ncpu)"
done
exit $fail
