#!/bin/bash

# $1 = cond, $2 = rep, $3 = seed
mv sim_cond$1_rep$2.RData scale_input.RData
Rscript sim_bart.R 1 $3
mv read_fold_1_all_BART.RData sim_cond$1_rep$2_BART.RData
rm -f scale_input.RData
