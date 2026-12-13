#!/bin/bash
cd "$(dirname "$0")/.."
PLL_FAMS=e PLL_NOZ=1 PLL_TAG=e ./main_pll3000 > /dev/null 2>results/polylog_ladders_3000digits_e.err
PLL_FAMS=fgh PLL_NOZ=1 PLL_TAG=f PLL_NOVAL=1 ./main_pll3000 > /dev/null 2>results/polylog_ladders_3000digits_f.err
echo done
