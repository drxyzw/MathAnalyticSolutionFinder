#!/bin/bash
# z45 round 3: neighbours of (5,1,3,4) at n<=8, then (5,1,3,4) to n=20
cd "$(dirname "$0")/.." || exit 1
run() { tag="z45_A$1B$2C$3r$4_n$5"; echo "=== $(date) start $tag"
  HA_NOVALID=${6:-1} HA_RANDMAX=100 HA_TSV=results/hankel_audit_${tag}_primes.tsv HA_TSV_N=results/hankel_audit_${tag}_byn.tsv \
    ./hankel_audit z45 $5 $1 $2 $3 $4 > results/hankel_audit_${tag}.txt 2>&1; echo "=== $(date) end $tag"; }
for cfg in "4 1 2 4" "5 1 2 4" "6 1 3 4" "7 1 4 4" "6 1 2 4" "7 1 3 4" "8 1 4 4"; do run $cfg 8; done
run 5 1 3 4 20 0
