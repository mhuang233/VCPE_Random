#!/bin/bash
set -e
STAGING=/staging/m/mhuang233/BJMSP
Rscript fit_estimates.R
tar czf estimates_out.tar.gz estimates_emp.csv estimates_emp_m7_slopes.csv icc_emp.csv tab_estimates_rows.tex tab_estimates_note.tex
cp estimates_out.tar.gz $STAGING/results/
rm -f data_*.RData *.rds
