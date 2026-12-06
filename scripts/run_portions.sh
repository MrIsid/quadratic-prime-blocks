#!/bin/sh
# Run a long qgen campaign in portions of |D|, skipping portions that are already finished.
# Usage: scripts/run_portions.sh NAME FIRST LAST STEP -- qgen-arguments...
# Example (X = 6e8, top 1%, |D| up to 4e13 in portions of 2e12):
#   scripts/run_portions.sh a6 0 38 2 -- top --L 41 --X 600000000 --score 3.147771
# Portion i processes i*1e12 < |D| <= (i+STEP)*1e12. A block of the requested length is reported
# by a line starting with "run" in NAME_i.txt; the last line "STATS ..." marks a finished portion.
set -u
NAME=$1; FIRST=$2; LAST=$3; STEP=$4; shift 5
QGEN=${QGEN:-./qgen}
E12=1000000000000
i=$FIRST
while [ "$i" -le "$LAST" ]; do
  out="${NAME}_$i.txt"
  if grep -q '^STATS' "$out" 2>/dev/null; then echo "[skip] $out"; i=$((i+STEP)); continue; fi
  echo "[$(date '+%F %T')] $out"
  "$QGEN" "$@" --dlo $((i*E12)) --dhi $(((i+STEP)*E12)) > "$out" 2> "log_$out"
  grep '^run' "$out" && echo "*** BLOCK FOUND in $out ***"
  i=$((i+STEP))
done
grep -h '^STATS' "${NAME}"_*.txt
