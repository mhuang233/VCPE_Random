
# ::: STUDY 2 -- POST-PROCESSING (revision) ::: #
# Reads results/result_<tag>_f<fold>_<method>_<mode>.RData and data/data_<tag>.RData
# Writes, for each prediction mode (new, obs), tables/<mode>/*.csv and figures/<mode>/*.pdf
#   R1.1  paired fold-level test, VCBART vs M7
#   R1.2  signal-to-noise table for the sigma clarification
#   R1.3  adaptive intercept: raw w0(x) and the identified a(x) = w0(x) + (sum_k w_k(x) - 1) m(x)
#   AE2   comparator rows and example-student figure
#   AE3   P(score below threshold) by method and flagging disagreement
# Methods with mode "both" (FE, soloBART) enter both mode tables
{
  rm(list = ls())
  library(tidyverse)
  # viridis palette, hard-coded so no extra package is needed inside the job
  pal <- c(VCBART = "#440154", BHS = "#46327E", BS = "#365C8D", BMA = "#277F8E", Selected = "#1FA187",
           FE = "#4AC16D", soloBART = "#A0DA39", M7 = "#FDE725")
  method_levels <- names(pal)
  threshold <- 420.07
}

### === Load everything once ===
files <- list.files("results", pattern = "^result_.*\\.RData$", full.names = TRUE)
metrics_all <- list(); students_all <- list(); extras_all <- list()
for (fp in files) {
  e <- new.env(); load(fp, envir = e)
  metrics_all[[fp]] <- e$metrics
  students_all[[fp]] <- e$student_test
  extras_all[[fp]] <- c(e$extras, list(tag = e$metrics$tag, fold = e$metrics$fold, method = e$metrics$method, mode = e$metrics$mode))
}
metrics_all <- bind_rows(metrics_all)
students_all <- bind_rows(students_all)
is_sim <- function(tag) tag != "emp"

data_files <- c(list.files("data", pattern = "^data_icc.*\\.RData$", full.names = TRUE),
                list.files(".", pattern = "^data_icc.*\\.RData$", full.names = TRUE))
snr <- bind_rows(lapply(data_files, function(fp) { e <- new.env(); load(fp, envir = e); e$snr_summary })) %>% distinct(tag, .keep_all = TRUE)
dir.create("tables", showWarnings = FALSE)
write_csv(snr, "tables/table_snr.csv")
print(snr)

cat("\nCompleteness (files per tag and method, both modes pooled):\n")
print(metrics_all %>% count(tag, method) %>% pivot_wider(names_from = method, values_from = n), n = 20)

### === Per-mode processing ===
for (MODE in c("new", "obs")) {
  tdir <- file.path("tables", MODE); fdir <- file.path("figures", MODE)
  dir.create(tdir, showWarnings = FALSE, recursive = TRUE); dir.create(fdir, showWarnings = FALSE, recursive = TRUE)

  metrics <- metrics_all %>% filter(mode %in% c(MODE, "both")) %>% mutate(method = factor(method, levels = method_levels))
  students <- students_all %>% filter(mode %in% c(MODE, "both")) %>% mutate(method = factor(method, levels = method_levels))
  extras <- Filter(function(x) x$mode %in% c(MODE, "both"), extras_all)

  cand_time <- bind_rows(lapply(extras, function(x) if (!is.null(x$candidate_time))
    tibble(tag = x$tag, fold = x$fold, candidate_time = x$candidate_time) else NULL)) %>% distinct(tag, fold, .keep_all = TRUE)
  metrics <- metrics %>% left_join(cand_time, by = c("tag", "fold")) %>%
    mutate(total_time = ifelse(method %in% c("BMA", "BS", "BHS", "Selected", "VCBART"), time_run + candidate_time, time_run))

  ### === Tables: simulation and empirical summaries ===
  summ <- metrics %>%
    group_by(tag, method) %>%
    summarise(n_folds = n(),
              across(c(in_rmse, out_rmse, in_smse, out_smse, in_coverage, out_coverage), list(mean = ~mean(.x), sd = ~sd(.x))),
              time_min = mean(total_time) / 60, .groups = "drop")
  write_csv(summ %>% filter(is_sim(tag)), file.path(tdir, "table_simulation.csv"))
  write_csv(summ %>% filter(!is_sim(tag)) %>% arrange(out_rmse_mean), file.path(tdir, "table_empirical.csv"))

  ### === R1.1: paired fold-level test, VCBART vs M7 ===
  paired <- metrics %>% filter(method %in% c("VCBART", "M7")) %>%
    select(tag, fold, method, out_rmse) %>% pivot_wider(names_from = method, values_from = out_rmse) %>% mutate(diff = VCBART - M7)
  paired_table <- paired %>% group_by(tag) %>%
    summarise(n_folds = n(), mean_diff = mean(diff), sd_diff = sd(diff),
              ci_lo = mean_diff - qt(0.975, n_folds - 1) * sd_diff / sqrt(n_folds),
              ci_hi = mean_diff + qt(0.975, n_folds - 1) * sd_diff / sqrt(n_folds),
              t_p = t.test(VCBART, M7, paired = TRUE)$p.value,
              wilcox_p = wilcox.test(VCBART, M7, paired = TRUE, exact = FALSE)$p.value, .groups = "drop")
  write_csv(paired_table, file.path(tdir, "table_paired_vcbart_m7.csv"))
  cat("\n=== mode", MODE, ": paired VCBART - M7 out-of-sample RMSE ===\n"); print(paired_table)

  ### === Interval width ===
  write_csv(students %>% group_by(tag, method) %>% summarise(mean_width = mean(hi - lo, na.rm = TRUE), .groups = "drop"),
            file.path(tdir, "table_interval_width.csv"))

  ### === R1.3: VCBART weight functions ===
  pick_w <- function(x) {
    w <- x$weights
    if (length(w) == 0) return(NULL)
    n_test <- nrow(x$test_X)
    mats <- lapply(w, function(b) if (is.list(b)) b$mean else b)
    hit <- which(sapply(mats, function(mm) !is.null(dim(mm)) && nrow(mm) == n_test))
    if (length(hit) == 0) return(NULL)
    mean_mat <- mats[[hit[1]]]
    out <- tibble(tag = x$tag, fold = x$fold, w0 = mean_mat[, 1], x$test_X)
    if (ncol(mean_mat) >= 7) for (k in 1:6) out[[paste0("w", k)]] <- mean_mat[, k + 1]
    out
  }
  w_all <- bind_rows(lapply(extras, function(x) if (x$method == "VCBART") pick_w(x) else NULL))
  if (nrow(w_all) > 0 && "w1" %in% names(w_all)) {
    bma_pred <- students %>% filter(method == "BMA") %>% select(tag, fold, childid, m = pred)
    w_adj <- w_all %>% left_join(bma_pred, by = c("tag", "fold", "childid")) %>%
      mutate(sum_w = w1 + w2 + w3 + w4 + w5 + w6, a = w0 + (sum_w - 1) * m)
    write_csv(w_adj %>% group_by(tag) %>%
                summarise(mean_w0 = mean(w0), sd_w0 = sd(w0), mean_abs_w0 = mean(abs(w0)), across(w1:w6, mean), mean_sum_w = mean(sum_w),
                          mean_a = mean(a), sd_a = sd(a), mean_abs_a = mean(abs(a)), .groups = "drop"),
              file.path(tdir, "table_vcbart_weights.csv"))
    write_csv(w_adj %>% filter(fold == 1), file.path(tdir, "weights_fold1_all_students.csv"))
    sig_cols <- c("0.1" = "#440154", "10" = "#31688E", "50" = "#35B779", "100" = "#FDE725")
    a_df <- w_adj %>% filter(fold == 1, str_detect(tag, "icc0.1_")) %>%
      mutate(sigma = factor(str_remove(str_extract(tag, "sigma.*"), "sigma"), levels = names(sig_cols)))
    if (nrow(a_df) > 0) {
      for (v in c("w0", "a")) {
        p1 <- ggplot(a_df, aes(x = .data[[v]], fill = sigma)) + geom_density(alpha = 0.6, colour = NA) +
          scale_fill_manual(values = sig_cols, name = expression(sigma)) +
          labs(x = if (v == "w0") expression(hat(w)[0](x)) else expression(hat(a)(x)), y = "Density") + theme_minimal(base_size = 11)
        p2 <- ggplot(a_df, aes(x = x1, y = .data[[v]], colour = sigma)) + geom_point(alpha = 0.15, size = 0.6) +
          geom_smooth(se = FALSE, method = "loess", linewidth = 0.8) +
          scale_colour_manual(values = sig_cols, name = expression(sigma)) +
          labs(x = "ESCS", y = if (v == "w0") expression(hat(w)[0](x)) else expression(hat(a)(x))) + theme_minimal(base_size = 11)
        ggsave(file.path(fdir, paste0("fig_", v, "_density.pdf")), p1, width = 5.5, height = 3.4)
        ggsave(file.path(fdir, paste0("fig_", v, "_escs.pdf")), p2, width = 5.5, height = 3.4)
      }
    }
    a_emp <- w_adj %>% filter(tag == "emp")
    if (nrow(a_emp) > 0) {
      p3 <- ggplot(a_emp, aes(x = x1, y = a)) + geom_point(alpha = 0.1, size = 0.6, colour = "#31688E") +
        geom_smooth(se = TRUE, method = "loess", linewidth = 0.8, colour = "#440154", fill = "#35B779") +
        labs(x = "ESCS", y = expression(hat(a)(x))) + theme_minimal(base_size = 11)
      ggsave(file.path(fdir, "fig_a_escs_empirical.pdf"), p3, width = 4.5, height = 3.6)
    }
  }

  ### === AE2 and AE3: example students and flagging, empirical fold 1 ===
  emp <- students %>% filter(tag == "emp")
  if (nrow(emp) > 0) {
    f1 <- emp %>% filter(fold == 1, method == "VCBART")
    q1 <- quantile(f1$x1, c(0.1, 0.9)); q2 <- quantile(f1$x2, c(0.1, 0.9))
    profiles <- list(
      "Low ESCS, low-ESCS school"   = function(d) d$x1 <= q1[1] & d$x2 <= q2[1],
      "Low ESCS, high-ESCS school"  = function(d) d$x1 <= q1[1] & d$x2 >= q2[2],
      "High ESCS, low-ESCS school"  = function(d) d$x1 >= q1[2] & d$x2 <= q2[1],
      "High ESCS, high-ESCS school" = function(d) d$x1 >= q1[2] & d$x2 >= q2[2],
      "Immigrant, low ESCS"         = function(d) d$x9 > 0 & d$x1 <= q1[1],
      "Non-immigrant, low ESCS"     = function(d) d$x9 == 0 & d$x1 <= q1[1])
    example_ids <- sapply(profiles, function(cond) { ids <- f1$childid[cond(f1)]; if (length(ids)) ids[1] else NA })
    examples <- emp %>% filter(fold == 1, childid %in% example_ids) %>%
      mutate(label = factor(names(example_ids)[match(childid, example_ids)], levels = names(profiles)))
    p_students <- ggplot(examples, aes(x = method, y = pred, colour = method)) +
      geom_hline(aes(yintercept = y), linetype = "dashed", colour = "grey55") +
      geom_hline(yintercept = threshold, linetype = "dotted", colour = "grey35") +
      geom_pointrange(aes(ymin = lo, ymax = hi), linewidth = 0.6) +
      scale_colour_manual(values = pal, guide = "none") + facet_wrap(~label, ncol = 3) +
      labs(x = NULL, y = "Predicted mathematics score, 95% interval") +
      theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
    ggsave(file.path(fdir, "fig_example_students.pdf"), p_students, width = 8, height = 5.5)
    write_csv(examples %>% select(label, childid, method, y, pred, lo, hi, p_below), file.path(tdir, "table_example_students.csv"))

    flag <- emp %>% filter(!is.na(p_below)) %>% mutate(flag = p_below > 0.5) %>%
      select(fold, childid, method, flag) %>% pivot_wider(names_from = method, values_from = flag)
    others <- setdiff(intersect(method_levels, names(flag)), "VCBART")
    flag_table <- tibble(comparison = paste("VCBART vs", others),
                         disagreement = sapply(others, function(m) mean(flag$VCBART != flag[[m]], na.rm = TRUE)),
                         n_students = nrow(flag))
    write_csv(flag_table, file.path(tdir, "table_flag_disagreement.csv"))
    print(flag_table)
  }

  ### === Convergence summaries ===
  rhat <- bind_rows(lapply(extras, function(x) if (!is.null(x$diagnostics))
    tibble(tag = x$tag, fold = x$fold, method = x$method, max_rhat = x$diagnostics$max_rhat,
           min_neff = x$diagnostics$min_neff, divergent = x$diagnostics$divergent) else NULL))
  write_csv(rhat, file.path(tdir, "table_diagnostics.csv"))
}

### === Mode comparison: out-of-sample RMSE and coverage side by side ===
cmp <- metrics_all %>% filter(mode != "both") %>% group_by(tag, mode, method) %>%
  summarise(out_rmse = mean(out_rmse), out_coverage = mean(out_coverage), .groups = "drop") %>%
  pivot_wider(names_from = mode, values_from = c(out_rmse, out_coverage))
write_csv(cmp, "tables/table_mode_comparison.csv")
print(cmp, n = 120)
