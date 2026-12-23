#!/usr/bin/env bash
# Join the archived interval pieces for HP2, CP6 and HP3: box, ray, cuts and tail lemma.
# Reads the archived outputs and recomputes no ball arithmetic. Standard library only.
set -euo pipefail
cd "$(dirname "$0")/w3_1"
exec python3 p6_combine.py HP2 CP6 HP3
