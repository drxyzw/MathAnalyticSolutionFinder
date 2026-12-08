#!/bin/bash
# (C) production chain: (ii) low degree at 1e5 digits with certificates, verify them, then (iii)(a),(b) in parallel.
cd "$(dirname "$0")/.."
echo "=== $(date) start (ii)"
LOWDEG_CERT=1 LOWDEG_THREADS=8 ./main_lowdeg > results/lowdeg_highprec_100000digits.txt 2>&1
echo "=== $(date) end (ii); verifying certificates"
for f in results/lowdeg_cert/*_100000digits.A; do
  b=$(basename "$f" _100000digits.A); name=${b%_deg*}; d=${b##*_deg}
  [ "$name" = phi_cbrt2 ] && continue
  echo "--- $b"; ./pslq_cert verify poly:$name:$d 220000 "$f" 2>&1 | tail -4
done > results/lowdeg_highprec_100000digits_certverify.txt
echo "=== $(date) start (iii)(a),(b)"
PSLQ_ALGO=m2l ./pslq_cert run poly:z3_pi3:50 9800 2.2 results/pslq_cert_z3_pi3_deg50_9800digits.A > results/pslq_cert_z3_pi3_deg50_9800digits.txt 2>&1 &
PSLQ_ALGO=m2l ./pslq_cert run zodd:99 9000 2.2 results/pslq_cert_zodd99_9000digits.A > results/pslq_cert_zodd99_9000digits.txt 2>&1 &
wait
echo "=== $(date) chain done"
