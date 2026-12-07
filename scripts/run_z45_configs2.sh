#!/bin/bash
# z45 Hankel margin scan, round 2 (r>=4 needed so (RP)'''(m)=0 for m<=Bn)
cd "$(dirname "$0")/.." || exit 1
NMAX=${1:-8}
for cfg in "5 1 3 4" "7 1 5 4" "8 1 6 4" "9 2 5 4" "6 1 3 5" "8 1 5 6" "9 1 6 5" "12 2 7 5"; do
  set -- $cfg; tag="z45_A$1B$2C$3r$4_n$NMAX"
  echo "=== $(date) start $tag"
  HA_NOVALID=1 HA_RANDMAX=100 HA_TSV=results/hankel_audit_${tag}_primes.tsv HA_TSV_N=results/hankel_audit_${tag}_byn.tsv \
    ./hankel_audit z45 $NMAX $1 $2 $3 $4 > results/hankel_audit_${tag}.txt 2>&1
  echo "=== $(date) end $tag"
done
