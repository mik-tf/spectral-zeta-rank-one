#!/usr/bin/env bash
# replay.sh: build cert_w3_1_wtest.c at -O0 and -O2, check that the binaries
# use no FMA and no hardware square root, run the same checks with both and
# require byte-identical output. Scratch files stay in ./build (local TMPDIR).
#
#   ./replay.sh            tiny local sanity set (a few seconds; the budgeted
#                          windings are expected to report FAIL, exit 2)
#   ./replay.sh full       Pass 3 sweep (Harbor only; minutes to hours)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
B="$HERE/build"
mkdir -p "$B"
export TMPDIR="$B"
CC="${CC:-cc}"
FLAGS="-std=c99 -Wall -Wextra -ffp-contract=off -fno-fast-math"
case "$(uname -m)" in x86_64) FLAGS="$FLAGS -mno-fma";; esac

for O in O0 O2; do
  "$CC" $FLAGS -$O -o "$B/wtest_$O" "$HERE/cert_w3_1_wtest.c"
  if objdump -d "$B/wtest_$O" | grep -Eiq '\b(v?fn?m(add|sub)[0-9a-z]*|v?sqrt[sp][sd]|fsqrt)\b'; then
    echo "FAIL: FMA or hardware sqrt in wtest_$O"; exit 1
  fi
done
echo "no FMA, no hardware sqrt in either binary"

if [ "${1:-}" = "full" ]; then
  # Pass 3 (Harbor): G-mode critical-strip boxes up to the Pass 1 line heights
  # and P-mode left boxes. Box list: space sigL sigR T h.
  JOBS=(
    "HP2 G 0.5 6 256 0.25 0"   "HP3 G 0.5 10 384 0.25 0"
    "CP6 G 0.5 10 384 0.25 0"  "OP2 G 0.5 14 1024 0.25 0"
    "RP4 G 0.5 3 64 0.25 0"
    "HP2 P -8 0.5 256 0.25 0"  "HP3 P -8 0.5 384 0.25 0"
    "CP6 P -8 0.5 384 0.25 0"  "OP2 P -8 0.5 1024 0.25 0"
    "RP4 P -8 0.5 64 0.25 0"
  )
else
  JOBS=(
    "RP4 P 0 0.25 1 0.25 2000"
    "HP2 F 0.25 2 6 0.5 2000"
  )
fi

run_all() {
  local bin="$1"
  for sp in OP2 HP2 HP3 CP6 RP4; do "$bin" point "$sp" 0.25 7.5; done
  for j in "${JOBS[@]}"; do
    set -- $j
    "$bin" wind "$1" "$2" "$3" "$4" "$5" "$6" "$7" || true
  done
}
run_all "$B/wtest_O0" > "$B/out_O0.txt"
run_all "$B/wtest_O2" > "$B/out_O2.txt"
if cmp -s "$B/out_O0.txt" "$B/out_O2.txt"; then
  echo "O0 and O2 outputs identical"
else
  echo "FAIL: O0 and O2 outputs differ"; diff "$B/out_O0.txt" "$B/out_O2.txt" | head; exit 1
fi
cat "$B/out_O0.txt"
sha256sum "$HERE/cert_w3_1_wtest.c" "$B/out_O0.txt"
