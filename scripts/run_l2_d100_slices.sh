#!/bin/bash
# L2 (E=2, D=100, H=1e7) over PRIMARY generator slices of width 5, one at a time; skips slices whose output already has a SUMMARY.
# Usage: scripts/run_l2_d100_slices.sh <lo> <hi>
cd "$(dirname "$0")/.." || exit 1
LO=$1; HI=$2
for ((g=LO; g<HI; g+=5)); do
  e=$((g+5)); [ $e -gt $HI ] && e=$HI
  out=results/lin_enum_L2_E2_D100_H1e7_g${g}-${e}.txt
  if grep -q "=== SUMMARY" "$out" 2>/dev/null; then echo "skip $out"; continue; fi
  echo "=== $(date) start slice $g-$e"
  ./lin_enum 10 L2 2 100 10000000 $g $e > "$out" 2>&1
  echo "=== $(date) end slice $g-$e"
done
