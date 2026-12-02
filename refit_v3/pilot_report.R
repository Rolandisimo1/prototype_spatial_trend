#!/usr/bin/env Rscript
# =============================================================================
# pilot_report.R -- REFIT v3 pilot: combine the 16 per-run summaries (pilot_summary.R) into the report tables.
# Usage: Rscript pilot_report.R <dir with the 16 <run>.rds files> <out dir>
# Tables (csv): pilot_trend_convergence.csv (one row per species x version), pilot_fields_chipmunk.csv
# Sign rule: a version "changes sign" against camonly when both 95% intervals exclude 0 on opposite sides; a version
# whose interval excludes 0 while camonly's spans it (or vice versa) is reported as "resolved / unresolved", not a flip.
# Point-estimate sign differences are listed separately (sign_of_mean_differs).
# =============================================================================
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); D <- a[1]; O <- a[2]; dir.create(O, showWarnings = FALSE, recursive = TRUE)
fs <- list.files(D, pattern = "_v2u_v3_win5_.*\\.rds$", full.names = TRUE); stopifnot(length(fs) == 16)
rows <- list(); fld <- list()
for (f in fs) {
  x <- readRDS(f); sp <- sub("_v2u_v3_win5_.*", "", x$run); v <- sub(".*_win5_", "", x$run)
  t <- x$trend["year_beta_pct", ]; cv <- as.data.table(x$conv)[!is.na(rhat)]
  # camonly has no iNat likelihood: theta0/theta1/iNat terms are prior-only draws (theta1 ~ N(1, 1)), not estimates
  if (v == "camonly") { x$theta1 <- NULL; cv <- cv[!param %in% c("theta0", "theta0c", "theta1", "overdisp_inat", "year_var", "total_var_beta")] }
  rows[[x$run]] <- data.table(species = sp, version = v, yb_pct = t[["mean"]], yb_lo = t[["q025"]], yb_hi = t[["q975"]], p_yb_pos = t[["p_pos"]],
    th1 = if (is.null(x$theta1)) NA_real_ else x$theta1[["mean"]], th1_lo = if (is.null(x$theta1)) NA_real_ else x$theta1[["q025"]],
    th1_hi = if (is.null(x$theta1)) NA_real_ else x$theta1[["q975"]],
    n_par = nrow(cv), share_rhat_gt_1.05 = mean(cv$rhat > 1.05), n_rhat_gt_1.1 = sum(cv$rhat > 1.1), max_rhat = max(cv$rhat),
    min_ess = min(cv$ess_bulk), min_ess_param = cv$param[which.min(cv$ess_bulk)],
    yb_rhat = cv[param == "year_beta", rhat], yb_ess = cv[param == "year_beta", ess_bulk])
  if (!is.null(x$fields)) {
    bg <- as.data.table(x$by_group)
    fld[[x$run]] <- data.table(species = sp, version = v, n_cell = x$fields$n_cell, r_pooled_within = x$fields$r_pooled_within,
      r_cell_median = median(x$fields$r_cell, na.rm = TRUE), share_cells_abs_r_gt_0.9 = mean(abs(x$fields$r_cell) > 0.9, na.rm = TRUE),
      r_of_posterior_means = x$fields$r_of_means,
      bg[group %in% c("MWMT_effect", "MCMT_effect", "link_occ_intercept"), .(group, share_rhat_gt_1.05, max_rhat, share_ess_lt_100, min_ess)])
  }
}
r <- rbindlist(rows)
excl <- function(lo, hi) ifelse(lo > 0, 1L, ifelse(hi < 0, -1L, 0L))
r[, dir := excl(yb_lo, yb_hi)]
co <- r[version == "camonly", .(species, cam_dir = dir, cam_mean = yb_pct)]
r <- merge(r, co, by = "species")
r[, vs_camonly := fifelse(version == "camonly", "-", fifelse(dir != 0 & cam_dir != 0 & dir != cam_dir, "SIGN CHANGE",
                    fifelse(dir == cam_dir, "same", fifelse(dir == 0, "unresolved (camonly resolved)", "resolved (camonly unresolved)"))))]
r[, sign_of_mean_differs := version != "camonly" & sign(yb_pct) != sign(cam_mean)]
ac <- dcast(r[version %in% c("a", "c")], species ~ version, value.var = "dir")
r <- merge(r, ac[, .(species, a_vs_c_flip = a != 0 & c != 0 & a != c)], by = "species")
setorder(r, species, version)
fwrite(r, file.path(O, "pilot_trend_convergence.csv"))
if (length(fld)) fwrite(rbindlist(fld), file.path(O, "pilot_fields.csv"))
print(r[, .(species, version, yb = sprintf("%+.2f [%+.2f, %+.2f]", yb_pct, yb_lo, yb_hi),
            theta1 = ifelse(is.na(th1), "-", sprintf("%.2f [%.2f, %.2f]", th1, th1_lo, th1_hi)),
            rhat105 = sprintf("%.1f%%", 100 * share_rhat_gt_1.05), n_rhat_gt_1.1, min_ess = round(min_ess), min_ess_param, vs_camonly, a_vs_c_flip)])
if (length(fld)) print(rbindlist(fld)[species == "eastern_chipmunk"], digits = 3)
