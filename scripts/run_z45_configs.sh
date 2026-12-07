#!/bin/bash
# z45 Hankel margin scan: several (A,B,C,r) configs, TSV dumps
cd "$(dirname "$0")/.." || exit 1
NMAX=${1:-10}
for cfg in "8 2 4 4" "7 2 3 4" "10 2 5 4" "6 1 4 4"; do
  set -- $cfg; tag="z45_A$1B$2C$3r$4_n$NMAX"
  echo "=== $(date) start $tag"
  HA_RANDMAX=100 HA_TSV=results/hankel_audit_${tag}_primes.tsv HA_TSV_N=results/hankel_audit_${tag}_byn.tsv \
    ./hankel_audit z45 $NMAX $1 $2 $3 $4 > results/hankel_audit_${tag}.txt 2>&1
  echo "=== $(date) end $tag"
done
