#!/bin/bash
# Wait for the previous queue (pid $1) to end after its current L2 slice, remove placeholder slice files,
# run the A10 continued-fraction search, then resume L2 slices 65-126.
cd "$(dirname "$0")/.." || exit 1
while kill -0 "$1" 2>/dev/null; do sleep 60; done
grep -l "^PLACEHOLDER" results/lin_enum_L2_E2_D100_H1e7_g*.txt | xargs -r rm -f
f=results/cf_search_zeta5_A10_al40_be40_ga40_c1000_M20.txt
echo "=== $(date) start $f"; ./cf_search A10 40 40 40 1000 10 > "$f" 2>&1; echo "=== $(date) end $f"
echo "=== $(date) resume L2 slices 65-126"
scripts/run_l2_d100_slices.sh 65 126
echo "=== $(date) queue done"
