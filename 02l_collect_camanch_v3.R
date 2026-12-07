#!/usr/bin/env Rscript
# 02l_collect_camanch_v3.R -- collect the v3 camera-anchored regional grid (01l_run_camanch_regional.R on the v3 inputs,
# arrays 2126430-32 at 8,000 iterations and 2126433 at 20,000 iterations, launched 2026-11-27) and compute regional
# power, as asked by Roland 2026-12-07:
#   * detection rate by true regional trend and by detecting camera site-years in the region;
#   * the 80%-power threshold (|true trend| in %/yr) as a function of detecting site-years.
# Same definitions as 02l_collect_camanch.R: a region-replicate has a REAL trend when |rep_true| > 0.1 (scenarios REAL and
# REAL_SPURIOUS); "detected" = the 95% interval of the reportable regional trend (year_beta + year_region) excludes 0
# AND the posterior mean has the true sign. The pre-fix grid (camanch_out_900w5) is processed the same way for comparison.
# Detecting site-years = r_cam_det_sites (camera site-years in the region with >= 1 detection; in this design each
# sampled site is one site-year).
# 80% threshold: logistic GLM detected ~ log(|true %/yr|) * log(detecting site-years), real-trend regions only, solved
# for |trend| at p = 0.8 on a grid of detecting site-years; flagged "extrapolated" outside the 5-95% range of observed
# detecting site-years or when the solved trend exceeds the largest simulated |trend|.
# Outputs (new files, refuse to overwrite) in sim_results/:
#   camanch_v3_region_rows.csv, camanch_v3_rep_rows.csv            (8,000 iterations, all 720 rows)
#   camanch_v3_it20k_region_rows.csv, camanch_v3_it20k_rep_rows.csv (20,000 iterations, 320 rows, same seeds)
#   camanch_v3_power_by_trend_detsites.csv (binned detection rates, v3 and pre-fix)
#   camanch_v3_power80_threshold.csv       (GLM thresholds, v3 and pre-fix)
suppressMessages(library(dplyr))
O <- "sim_results"
outs <- file.path(O, c("camanch_v3_region_rows.csv", "camanch_v3_rep_rows.csv", "camanch_v3_it20k_region_rows.csv",
                       "camanch_v3_it20k_rep_rows.csv", "camanch_v3_power_by_trend_detsites.csv", "camanch_v3_power80_threshold.csv"))
if (any(file.exists(outs))) stop("exists, refusing to overwrite: ", paste(outs[file.exists(outs)], collapse = ", "))
rd <- function(d) { f <- list.files(file.path(O, d), "^row_[0-9]+[.]rds$", full.names = TRUE); L <- lapply(f, readRDS)
  list(rep = bind_rows(lapply(L, `[[`, "rep")), reg = bind_rows(lapply(L, `[[`, "region"))) }
v3 <- rd("camanch_out_v3_900w5"); v3k <- rd("camanch_out_v3_900w5_it20k"); old <- rd("camanch_out_900w5")
stopifnot(nrow(v3$rep) == 720, nrow(v3k$rep) == 320, nrow(old$rep) == 720)
cat("v3 status:", paste(names(table(v3$rep$status)), table(v3$rep$status)), "| it20k:", paste(names(table(v3k$rep$status)), table(v3k$rep$status)), "\n")
write.csv(v3$reg, outs[1], row.names = FALSE); write.csv(v3$rep, outs[2], row.names = FALSE)
write.csv(v3k$reg, outs[3], row.names = FALSE); write.csv(v3k$rep, outs[4], row.names = FALSE)

prep <- function(reg, grid) reg %>% mutate(grid = grid, real = abs(rep_true) > 0.1, detected = rep_excl0 & rep_sign_ok,
  abs_pct = abs(rep_pct_true), det_sy = r_cam_det_sites)
R <- bind_rows(prep(v3$reg, "v3"), prep(old$reg, "pre-fix"))
tb <- c(0, 5, 10, 20, 40, Inf); db <- c(-Inf, 9, 24, 49, 99, 249, Inf)
bins <- R %>% filter(real) %>% mutate(
  true_trend_bin = cut(abs_pct, tb, right = FALSE, labels = c("<5", "5-10", "10-20", "20-40", ">=40")),
  det_site_years_bin = cut(det_sy, db, labels = c("0-9", "10-24", "25-49", "50-99", "100-249", ">=250"))) %>%
  group_by(grid, true_trend_bin, det_site_years_bin) %>%
  summarise(n = n(), detection_rate = round(mean(detected), 3), .groups = "drop")
write.csv(bins, outs[5], row.names = FALSE)

grid_sy <- c(5, 10, 25, 50, 100, 250, 500, 1000)
thr <- bind_rows(lapply(split(R %>% filter(real, det_sy > 0), ~ grid), function(d) {
  m <- glm(detected ~ log(abs_pct) * log(det_sy), family = binomial, data = d); b <- coef(m); q <- qlogis(0.8)
  lo <- quantile(d$det_sy, .05); hi <- quantile(d$det_sy, .95)
  bind_rows(lapply(grid_sy, function(s) { ls <- log(s); slope <- b[2] + b[4] * ls
    t80 <- if (slope > 0) exp((q - b[1] - b[3] * ls) / slope) else NA
    data.frame(grid = d$grid[1], det_site_years = s, power80_pct_per_yr = round(unname(t80), 2),
               extrapolated = s < lo | s > hi | is.na(t80) | t80 > max(d$abs_pct), n_regions = nrow(d)) })) }))
write.csv(thr, outs[6], row.names = FALSE)
cat("\nDetection rate, real-trend regions (v3):\n"); print(as.data.frame(tidyr::pivot_wider(bins %>% filter(grid == "v3") %>% select(-n), names_from = det_site_years_bin, values_from = detection_rate)))
cat("\n80%-power threshold (|true trend| %/yr) by detecting site-years:\n"); print(thr)
cat("\nwrote", outs, sep = "\n  ")
