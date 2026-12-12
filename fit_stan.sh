#!/bin/bash
set -e
# $1 = tag, $2 = fold, $3 = m
STAGING=/staging/m/mhuang233/BJMSP
Rscript fit_stan.R $1 $2 $3
cp stan_$1_f$2_m$3.RData $STAGING/stan/
if [ "$3" = "7" ]; then cp result_$1_f$2_M7_new.RData result_$1_f$2_M7_obs.RData $STAGING/results/; fi
rm -f stan_*.RData result_*.RData data_*.RData
