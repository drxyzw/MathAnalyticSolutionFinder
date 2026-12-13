#!/bin/bash
cd "$(dirname "$0")/.."
LOWDEG_CERT=1 LOWDEG_THREADS=8 LOWDEG_TARGETS=exp_z3,cos_z3,tan_z3,log_z3,phi_cbrt2 ./main_lowdeg > results/lowdeg_highprec_100000digits_E2.txt 2>&1
for t in exp_z3 cos_z3 tan_z3 log_z3; do for d in 2 3 4 5 6; do
  echo "--- ${t}_deg$d"; ./pslq_cert verify poly:$t:$d 220000 results/lowdeg_cert/${t}_deg${d}_100000digits.A 2>&1 | tail -3
done; done > results/lowdeg_highprec_100000digits_E2_certverify.txt
echo "chunk2 done $(date)"
