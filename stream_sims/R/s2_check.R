#!/usr/bin/env Rscript
# s2_check.R -- recompute every number in the Stage 2 report from the raw fit outputs (not from the summary csvs).
# Usage: Rscript R/s2_check.R <dir holding cov_<sp>_h<0|1>/ and mirror_compare.csv>
suppressPackageStartupMessages(library(data.table))
H <- commandArgs(TRUE)[1]; pc <- function(x) 100 * (exp(x) - 1)
cov_of <- function(d) {
  fs <- list.files(file.path(H, d), pattern = "_rep[0-9]+\\.rds$", full.names = TRUE)
  r <- rbindlist(lapply(fs, function(f) { x <- readRDS(f); if (is.null(x$sm)) return(NULL)
    rbindlist(lapply(c("A", "B", "C", "N"), function(k) { s <- x$sm[[k]]
      data.table(tier = k, scen = x$scen, rep = x$rep, c95 = s$true >= s$q025 & s$true <= s$q975, err = pc(s$mean) - pc(s$true), sd = 100 * s$sd,
                 t = if (!is.null(x$t_all)) x$t_all else sum(x$t)) })) }))
  r[, .(fits = uniqueN(paste(scen, rep)), cover95 = round(mean(c95), 3), rmse = round(sqrt(mean(err^2)), 2), mean_sd = round(mean(sd), 2),
        median_fit_min = round(median(t) / 60, 1)), by = tier]
}
for (d in c("cov_bobcat_h0", "cov_fisher_h0", "cov_fisher_h1")) if (dir.exists(file.path(H, d))) { cat("\n==", d, "\n"); print(cov_of(d)) }
m <- fread(file.path(H, "mirror_compare.csv"))
cat("\n== mirror vs NIMBLE: fits", uniqueN(m[, paste(driver, row)]), " failed (no SE)", uniqueN(m[is.na(ratio), paste(driver, row)]), "\n")
m <- m[!is.na(ratio)]
print(m[, .(n = .N, median_ratio = round(median(ratio), 2), min_ratio = round(min(ratio), 2), max_ratio = round(max(ratio), 2),
            n_below_0.769 = sum(ratio < 1 / 1.3), all_data_match = all(data_match),
            cover95_tmb = round(mean(abs(tmb_est - true) < 1.96 * tmb_sd), 3), cover95_nimble = round(mean(abs(nimble_mean - true) < 1.96 * nimble_sd), 3),
            detect_tmb = round(mean(abs(tmb_est) > 1.96 * tmb_sd), 3), detect_nimble = round(mean(abs(nimble_mean) > 1.96 * nimble_sd), 3),
            median_tmb_min = round(median(tmb_sec) / 60, 1)), by = .(driver, quantity, n_site)])
