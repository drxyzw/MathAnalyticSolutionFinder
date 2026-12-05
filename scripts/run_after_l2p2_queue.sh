#!/bin/bash
# Wait for L2 part 2 queue (pid $1), then: GZA D1-only w=3,5 -> GZA wide z w=3,5 -> GZA w=7 (450 digits) -> L2 parts 3-5 (resumable slices).
cd "$(dirname "$0")/.." || exit 1
while kill -0 "$1" 2>/dev/null; do sleep 60; done
export PSLQ_ALGO=m2l
f=results/zeta_pochhammer_D1only_w35_300digits.txt
grep -q "===== SUMMARY" "$f" 2>/dev/null || { echo "=== $(date) start $f"; ZETA_POCH_D1_ONLY=1 ./main_poch 300 3 5 > "$f" 2>&1; }
f=results/zeta_pochhammer_widez_w35_300digits_E1G1B30zmax099.txt
grep -q "===== SUMMARY" "$f" 2>/dev/null || { echo "=== $(date) start $f"; ZETA_POCH_ZNEW=1 ZETA_POCH_ZMAX=0.99 ZETA_POCH_E=1 ZETA_POCH_G=1 ZETA_POCH_PRIMEBUDGET=30 ./main_poch 300 3 5 > "$f" 2>&1; }
f=results/zeta_pochhammer_w7_450digits_z0.9.txt
grep -q "===== SUMMARY" "$f" 2>/dev/null || { echo "=== $(date) start $f"; ZETA_POCH_CONFIRM_DIGITS=900 ./main_poch 450 7 > "$f" 2>&1; }
echo "=== $(date) start L2 parts 3-5"
scripts/run_l2_d100_slices.sh 50 126
echo "=== $(date) queue done"
