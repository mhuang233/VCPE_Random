# Bayesian Predictive Ensembles for Random Effects Specification Uncertainty

Code for the simulation study and the PISA 2018 application in Huang and Lyu (in press), *British Journal of Mathematical and Statistical Psychology*.

## Files

| File | Purpose |
|---|---|
| `inputs.RData` | Input to `gen_data.R`: the PISA analysis sample and the data-generating parameters |
| `gen_data.R` | Generates the twelve simulated data sets and the PISA file, with fold indices |
| `s2_utils.R` | Shared helpers: fold preparation, metrics, mixture sampling, file naming |
| `s2_stan_models.R` | Stan code for the candidate models M1 to M6 and the reference model M7 |
| `fit_stan.R` | Fits one model for one condition and fold |
| `s2_candidates.R` | Loads the six candidate fits of a condition and fold |
| `fit_bma.R` | BMA, the selected single specification, and the fixed-effects regression |
| `fit_bsbhs.R`, `bhs_shrink.stan` | Bayesian stacking and Bayesian hierarchical stacking |
| `fit_vcbart.R` | VCBART ensemble with adaptive intercept |
| `fit_solobart.R` | Single BART fit |
| `collect.R` | Tables and figures |
| `collect_candidates.R` | Per-candidate accuracy and the specification chosen in each fold |
| `fit_estimates.R` | Full-sample parameter estimates for M1 to M7 and the ICCs on the PISA data |
| `*.sh`, `*.sub`, `args/`, `s2.dag` | HTCondor wrappers, submit files, argument lists, and the DAG |

Run order: `condor_submit_dag s2.dag`, then `collect_candidates.sub` and `fit_estimates.sub`. All jobs use the Docker image `mhuang233/flexbart:v11` and seed 233.

## Citation

```bibtex
@article{huang_bayesian_2026,
  author  = {Huang, Mingya and Lyu, Weicong},
  title   = {Bayesian Predictive Ensembles for Random Effects Specification Uncertainty: {Capturing} Individual Heterogeneity in Large-Scale Assessments},
  journal = {British Journal of Mathematical and Statistical Psychology},
  year    = {2026},
  note    = {Advance online publication}
}
```