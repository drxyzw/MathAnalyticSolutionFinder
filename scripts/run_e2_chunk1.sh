#!/bin/bash
# E2 chunk 1: poly:50 certificates at 9800 digits (4 jobs) + linear specs (A,C,B serial; D; E)
cd "$(dirname "$0")/.."
export PSLQ_ALGO=m2l
for t in exp_z3 cos_z3 tan_z3 log_z3; do
  ./pslq_cert run poly:$t:50 9800 2.2 results/pslq_cert_${t}_deg50_9800digits.A > results/pslq_cert_${t}_deg50_9800digits.txt 2>&1 &
done
( ./pslq_cert run lin:A 100000 2.2 results/pslq_cert_lin_A_100000digits.A > results/pslq_cert_lin_A_100000digits.txt 2>&1
  ./pslq_cert run lin:C 50000 2.2 results/pslq_cert_lin_C_50000digits.A > results/pslq_cert_lin_C_50000digits.txt 2>&1
  ./pslq_cert run lin:B 100000 2.2 results/pslq_cert_lin_B_100000digits.A > results/pslq_cert_lin_B_100000digits.txt 2>&1 ) &
./pslq_cert run lin:D 100000 2.2 results/pslq_cert_lin_D_100000digits.A > results/pslq_cert_lin_D_100000digits.txt 2>&1 &
./pslq_cert run lin:E 100000 2.2 results/pslq_cert_lin_E_100000digits.A > results/pslq_cert_lin_E_100000digits.txt 2>&1 &
wait
echo "chunk1 done $(date)"
