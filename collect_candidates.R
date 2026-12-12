### === collect_candidates.R: performance of each candidate M1-M6 and the selected model per cell ===
# Reads stan/stan_<tag>_f<fold>_m<m>.RData and data/data_<tag>.RData
# Writes tables/table_candidates_<mode>.csv (RMSE and coverage per candidate) and tables/table_selected.csv
{
  rm(list = ls())
  library(tidyverse)
  source("s2_utils.R")
  dir.create("tables", showWarnings = FALSE)
}
files <- list.files("stan", pattern = "^stan_.*_m[1-6]\\.RData$", full.names = TRUE)
rows <- list(); sel <- list()
data_cache <- list()
for (fp in files) {
  e <- new.env(); load(fp, envir = e)
  tag <- e$tag; fold <- e$fold; m <- e$m
  if (is.null(data_cache[[tag]])) { d <- new.env(); load(file.path("data", paste0("data_", tag, ".RData")), envir = d); data_cache[[tag]] <- as.list(d) }
  fd <- prep_fold(data_cache[[tag]], fold, 233)
  for (mode in c("new", "obs")) {
    pt <- e[[paste0("pred_test_", mode)]]; dt_ <- e[[paste0("draws_test_", mode)]]
    rows[[length(rows) + 1]] <- data.frame(
      tag = tag, fold = fold, model = paste0("M", m), mode = mode, elpd_loo = e$elpd_loo,
      in_rmse = sqrt(mean((fd$Y_train - e$pred_train)^2)), out_rmse = sqrt(mean((fd$Y_test - pt)^2)),
      in_coverage = mean(fd$Y_train >= qlo(e$draws_train) & fd$Y_train <= qhi(e$draws_train)),
      out_coverage = mean(fd$Y_test >= qlo(dt_) & fd$Y_test <= qhi(dt_)))
  }
}
cand <- bind_rows(rows)
for (mode in c("new", "obs")) {
  write_csv(cand %>% filter(mode == !!mode) %>% group_by(tag, model) %>%
              summarise(across(c(elpd_loo, in_rmse, out_rmse, in_coverage, out_coverage), list(mean = mean, sd = sd)), .groups = "drop"),
            paste0("tables/table_candidates_", mode, ".csv"))
}
selected <- cand %>% filter(mode == "obs") %>% group_by(tag, fold) %>% slice_max(elpd_loo, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(tag, fold, selected = model, elpd_loo)
write_csv(selected, "tables/table_selected.csv")
print(selected %>% count(tag, selected) %>% pivot_wider(names_from = selected, values_from = n, values_fill = 0), n = 20)
print(cand %>% filter(mode == "obs", tag == "emp") %>% group_by(model) %>% summarise(elpd = mean(elpd_loo), in_rmse = mean(in_rmse), out_rmse = mean(out_rmse), out_cov = mean(out_coverage)))
