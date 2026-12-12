#!/bin/bash
set -e
# $1 = tag, $2 = fold, $3 = mode
STAGING=/staging/m/mhuang233/BJMSP
cp $STAGING/stan/stan_$1_f$2_m[1-6].RData .
Rscript fit_bsbhs.R $1 $2 $3
cp result_$1_f$2_BS_$3.RData result_$1_f$2_BHS_$3.RData $STAGING/results/
rm -f stan_*.RData result_*.RData data_*.RData
