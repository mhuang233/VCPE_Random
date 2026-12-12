#!/bin/bash
set -e
STAGING=/staging/m/mhuang233/BJMSP
mkdir -p results
cp $STAGING/results/result_*.RData results/
Rscript collect.R
tar czf collect_out.tar.gz tables figures
rm -rf results
