#!/usr/bin/env Rscript
# 02l_collect_camanch.R -- collect the 720-fit camera-anchored regional grid
# (01l_run_camanch_regional.R, arrays 2069261-63, 2026-11-24) into one region
# table and a scenario x volume summary. Reads sim_results/camanch_out_900w5/.
# "rep" = the reportable regional trend year_beta + year_region (camera
# scale); "yrv" = the iNat-only regional sink year_region_var.
suppressMessages(library(dplyr))
d <- "sim_results/camanch_out_900w5"
f <- list.files(d, "^row_\\d+\\.rds$", full.names = TRUE)
L <- lapply(f, readRDS)
rep <- bind_rows(lapply(L, `[[`, "rep"))
reg <- bind_rows(lapply(L, `[[`, "region"))
cat("rows", nrow(rep), " status:", paste(names(table(rep$status)), table(rep$status)), "\n")
cat("region-replicates", nrow(reg), "\n")

reg <- reg %>% mutate(real = abs(rep_true) > 0.1, conv_bad = rep_rhat > 1.05 | rep_ess < 100)

s <- reg %>% group_by(scenario, n_site, inat_records) %>% summarise(
  n = n(),
  sign_ok_real   = mean(rep_sign_ok[real]),          # posterior mean has the true sign
  power_real     = mean((rep_excl0 & rep_sign_ok)[real]),  # 95% CrI excludes 0, right sign
  fpr_null       = mean(rep_excl0[rep_true == 0]),   # CrI excludes 0 when true is 0
  bias           = mean(rep_mean - rep_true),
  rmse           = sqrt(mean((rep_mean - rep_true)^2)),
  coverage       = mean(rep_covered),
  med_sd         = median(rep_sd),
  leak_slope     = if (var(yrv_true) > 0) unname(coef(lm(I(rep_mean - rep_true) ~ yrv_true))[2]) else NA_real_,
  leak_r         = if (var(yrv_true) > 0) cor(rep_mean - rep_true, yrv_true) else NA_real_,
  conv_fail      = mean(conv_bad),
  .groups = "drop") %>% mutate(across(where(is.double), ~ round(.x, 3)))
s$sign_ok_real[!s$scenario %in% c("REAL", "REAL_SPURIOUS")] <- NA
s$power_real[!s$scenario %in% c("REAL", "REAL_SPURIOUS")] <- NA
write.csv(reg, "camanch_grid_region_rows.csv", row.names = FALSE)
write.csv(s, "camanch_grid_summary.csv", row.names = FALSE)

# log-log slopes of regional posterior SD on per-region data volume
reg2 <- reg %>% filter(r_cam_det_sites > 0, r_inat_records > 0)
m <- lm(log(rep_sd) ~ log(r_cam_det_sites) + log(r_inat_records), data = reg2)
cat("\nlog(rep_sd) ~ log(camera detecting sites) + log(iNat records):\n"); print(round(coef(summary(m)), 3))
cat("\nruntime (min) by cameras:\n"); print(rep %>% group_by(n_site) %>% summarise(med = median(elapsed_sec)/60, max = max(elapsed_sec)/60))
options(width = 200); print(as.data.frame(s))
