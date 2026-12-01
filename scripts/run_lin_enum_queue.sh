#!/bin/bash
# Sequential production queue for lin_enum (family B). One job at a time.
cd "$(dirname "$0")/.." || exit 1
run() { echo "=== $(date) start $*"; ./lin_enum 10 "$@"; echo "=== $(date) end $*"; }
run L1 2 100 10000000 > results/lin_enum_L1_E2_D100_H1e7.txt 2>&1
run L2 2 30 10000000 > results/lin_enum_L2_E2_D30_H1e7.txt 2>&1
run L2 1 50 10000000 > results/lin_enum_L2_E1_D50_H1e7.txt 2>&1
run L3 2 12 100000 > results/lin_enum_L3_E2_D12_H1e5.txt 2>&1
