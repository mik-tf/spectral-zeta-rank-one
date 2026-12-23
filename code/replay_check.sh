#!/usr/bin/env bash
# Run replay.sh (C99 cross-check at -O0 and -O2) and print its output without machine paths.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
out="$(bash "$HERE/replay.sh")"
printf '%s\n' "$out" | sed -E 's#^([0-9a-f]{64})  .*/#\1  #'
grep -q '^O0 and O2 outputs identical$' <<<"$out"
echo "O0 == O2"
