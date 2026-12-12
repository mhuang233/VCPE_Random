### === s2_candidates.R: load the six candidate fits for one cell and prediction mode ===
# Sourced by fit_bma.R, fit_bsbhs.R, fit_vcbart.R after tag, fold, mode are set
cand <- lapply(1:6, function(m) { e <- new.env(); load(stan_file(tag, fold, m), envir = e); as.list(e) })
preds_train <- sapply(cand, `[[`, "pred_train")
preds_test <- sapply(cand, `[[`, paste0("pred_test_", mode))
draws_train <- lapply(cand, `[[`, "draws_train")
draws_test <- lapply(cand, `[[`, paste0("draws_test_", mode))
loo_objects <- lapply(cand, `[[`, "loo_obj")
elpd <- sapply(cand, `[[`, "elpd_loo")
lpd_train <- sapply(loo_objects, function(l) l$pointwise[, "elpd_loo"])
candidate_time <- sum(sapply(cand, `[[`, "fit_time"))
K <- 6
