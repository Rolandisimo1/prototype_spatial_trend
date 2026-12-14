#!/usr/bin/env Rscript
# 02k_tier1_followup.R -- Tier 1 v3 follow-up from the collected rows (Roland 2026-12-08; no new runs).
# Input: sim_results/tier1_v3_collect/tier1_rows.csv (02k_collect_tier1.R; OK rows only). Trends in %/yr use the fleet
# conversion 100*(exp(x * s_occ) - 1) already in the rows (yb_pct_true, yb_pct_mean, yb_pct_lb, yb_pct_ub).
# 1. Per block x true trend: mean estimated %/yr, bias, detection rate. "Detected" = the 95% interval excludes 0 AND
#    the posterior mean has the true sign (as the regional grid, 02l_collect_camanch_v3.R).
# 2. 80%-power threshold, per block: logistic GLM detected ~ log(|true %/yr|) * log(detecting site-years) on the
#    non-null replicates, solved for |trend| at p = 0.8 at the block's 10/25/50/75/90% detecting site-years;
#    "extrapolated" when the solution lies outside the simulated |trend| range of that block. Also the plain
#    detection rate at each simulated trend (no model).
# 3. VOL bias (%/yr): by ESS >= 100 vs < 100 (yb_ess), and by iNat records per camera site (inat_records / n_site),
#    each split by true trend.
# Outputs (refuse to overwrite) in sim_results/tier1_v3_collect/: tier1_v3_trend_pct_by_block.csv,
# tier1_v3_power80_threshold.csv, tier1_v3_vol_bias_by_ess.csv, tier1_v3_vol_bias_by_records_per_site.csv
suppressMessages(library(dplyr))
D <- "sim_results/tier1_v3_collect"
outs <- file.path(D, c("tier1_v3_trend_pct_by_block.csv", "tier1_v3_power80_threshold.csv",
                       "tier1_v3_vol_bias_by_ess.csv", "tier1_v3_vol_bias_by_records_per_site_v2.csv"))
# 2026-12-08: the first run's tier1_v3_vol_bias_by_records_per_site.csv was wrong (the ESS-split and null columns read the
# already-summarised bias_pct); table 4 now writes _v2. Each table is written only if its file does not exist yet.
wr <- function(x, f) if (file.exists(f)) cat("exists, not rewritten:", f, "\n") else write.csv(x, f, row.names = FALSE)
r <- read.csv(file.path(D, "tier1_rows.csv")) %>%
  mutate(bias_pct = yb_pct_mean - yb_pct_true, abs_pct = abs(yb_pct_true),
         detected = yb_pct_lb > 0 | yb_pct_ub < 0, sign_ok = sign(yb_pct_mean) == sign(yb_pct_true),
         det_power = detected & sign_ok, det_sy = r_cam_det_sites, rps = inat_records / n_site)

t1 <- r %>% group_by(block, true_pct = round(yb_pct_true, 2)) %>%
  summarise(reps = n(), mean_est_pct = round(mean(yb_pct_mean), 2), bias_pct = round(mean(bias_pct), 2),
            median_ci_width_pct = round(median(yb_pct_ub - yb_pct_lb), 1),
            detect_rate = round(mean(if (true_pct[1] == 0) detected else det_power), 3),
            coverage = round(mean(yb_pct_lb <= yb_pct_true & yb_pct_ub >= yb_pct_true), 3), .groups = "drop")
wr(t1, outs[1])
cat("year_beta in %/yr by block and true trend (detect_rate at 0 = false-positive rate):\n"); print(as.data.frame(t1))

q <- qlogis(0.8)
t2 <- bind_rows(lapply(split(r %>% filter(abs_pct > 0, det_sy > 0), ~ block), function(d) {
  m <- glm(det_power ~ log(abs_pct) * log(det_sy), family = binomial, data = d); b <- coef(m)
  sy <- quantile(d$det_sy, c(.1, .25, .5, .75, .9))
  bind_rows(lapply(seq_along(sy), function(i) { ls <- log(sy[i]); sl <- b[2] + b[4] * ls
    t80 <- if (sl > 0) exp((q - b[1] - b[3] * ls) / sl) else NA
    data.frame(block = d$block[1], det_site_years_quantile = names(sy)[i], det_site_years = round(unname(sy[i])),
               power80_pct_per_yr = round(unname(t80), 1),
               extrapolated = is.na(t80) || t80 < min(d$abs_pct) || t80 > max(d$abs_pct), n_reps = nrow(d)) })) }))
wr(t2, outs[2])
cat("\n80%-power threshold (|true trend| %/yr) by detecting camera site-years:\n"); print(t2, row.names = FALSE)

v <- r %>% filter(block == "VOL")
t3 <- bind_rows(v %>% mutate(ess_group = ifelse(yb_ess >= 100, "ESS >= 100", "ESS < 100")) %>%
                  group_by(ess_group, true_pct = round(yb_pct_true, 2)) %>%
                  summarise(reps = n(), bias_pct = round(mean(bias_pct), 2), median_bias_pct = round(median(bias_pct), 2),
                            coverage = round(mean(yb_pct_lb <= yb_pct_true & yb_pct_ub >= yb_pct_true), 3), .groups = "drop"),
                v %>% mutate(ess_group = ifelse(yb_ess >= 100, "ESS >= 100", "ESS < 100")) %>% group_by(ess_group) %>%
                  summarise(true_pct = NA, reps = n(), bias_pct = round(mean(bias_pct), 2), median_bias_pct = round(median(bias_pct), 2),
                            coverage = round(mean(yb_pct_lb <= yb_pct_true & yb_pct_ub >= yb_pct_true), 3), .groups = "drop"))
wr(t3, outs[3])
cat("\nVOL bias (%/yr) by ESS of year_beta (true_pct NA = all trends):\n"); print(as.data.frame(t3))

t4 <- v %>% group_by(n_site, inat_records, records_per_site = signif(rps, 3)) %>%
  summarise(reps = n(), bias_null = round(mean(bias_pct[yb_pct_true == 0]), 2),
            share_ess_lt100 = round(mean(yb_ess < 100), 3),
            bias_ess_ge100 = round(mean(bias_pct[yb_ess >= 100]), 2), n_ess_ge100 = sum(yb_ess >= 100),
            bias_ess_lt100 = round(mean(bias_pct[yb_ess < 100]), 2), bias_all = round(mean(bias_pct), 2), .groups = "drop") %>% arrange(records_per_site)
wr(t4, outs[4])
cat("\nVOL bias (%/yr) by iNat records per camera site:\n"); print(as.data.frame(t4))
cat("Spearman(records per site, bias) over VOL replicates:", round(cor(v$rps, v$bias_pct, method = "spearman"), 3), "\n")
cat("VOL ESS: median", round(median(v$yb_ess)), "; share < 100", round(mean(v$yb_ess < 100), 3), "\n")
