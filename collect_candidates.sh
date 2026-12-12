#!/bin/bash
set -e
STAGING=/staging/m/mhuang233/BJMSP
mkdir -p stan
cp $STAGING/stan/stan_*_m[1-6].RData stan/
Rscript collect_candidates.R
tar czf candidates_out.tar.gz tables
rm -rf stan
