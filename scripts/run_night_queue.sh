#!/bin/bash
# Overnight queue (2026-12-02): waits for the running ./main (multiplicative wide sweep), then runs B and C sequentially.
cd "$(dirname "$0")/.." || exit 1
while pgrep -x main >/dev/null; do sleep 60; done
scripts/inhibit_on_ac.sh $$ >/dev/null 2>&1 &
scripts/run_lin_enum_queue.sh
echo "=== $(date) start C1"; ZETA3_TEPW_C1_THREADS=10 ./main_tepw C1 1200 > results/zeta3_transc_exponent_wide_C1_1200digits.txt 2>&1; echo "=== $(date) end C1"
echo "=== $(date) start C3"; ZETA3_TEPC3_THREADS=10 ./main_tepw C3 600 12 > results/zeta3_transc_exponent_wide_C3_600digits_deg12.txt 2>&1; echo "=== $(date) end C3"
