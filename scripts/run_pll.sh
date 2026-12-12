#!/bin/bash
cd "$(dirname "$0")/.."
PLL_FAMS=abc PLL_TAG=abc ./main_pll2000 > results/polylog_ladders_2000digits_abc.log 2>&1
PLL_FAMS=d PLL_MS=3,5,7,9,11 PLL_TAG=d PLL_NOVAL=1 ./main_pll3000 > results/polylog_ladders_3000digits_d.log 2>&1
echo done
