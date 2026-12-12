#!/bin/bash
set -e
# $1 = tag, $2 = fold
STAGING=/staging/m/mhuang233/BJMSP
Rscript fit_solobart.R $1 $2
cp result_$1_f$2_soloBART_both.RData $STAGING/results/
rm -f result_*.RData data_*.RData
