#!/usr/bin/env Rscript
# report_pilot_v4_vs_v3.R -- tabulate the pulled pilot summaries (laptop, small rds only):
#   v3 pilot (refit_v3/pilot_summary_pull, HPC_r2, no feature type), item 3 check run (refit_v3/check_r3_summary_pull,
#   HPC_r3, feature type), v4 pilot (refit_v4/pilot_summary_v4_pull, HPC_v4, v4 camera record + feature type).
# Writes refit_v4/pilot_v4_vs_v3_table.csv (refuses to overwrite).
out <- "refit_v4/pilot_v4_vs_v3_table.csv"; if (file.exists(out)) stop("exists: ", out)
src <- c(v3 = "refit_v3/pilot_summary_pull", r3 = "refit_v3/check_r3_summary_pull", v4 = "refit_v4/pilot_summary_v4_pull")
rows <- list()
for (s in names(src)) for (f in list.files(src[[s]], "[.]rds$", full.names = TRUE)) {
  x <- readRDS(f); bg <- x$by_group; g <- function(p, k) if (p %in% bg$group) bg[bg$group == p, k] else NA
  rows[[length(rows) + 1]] <- data.frame(set = s, run = x$run, chains = nrow(x$meta), n = x$meta[1, "n"],
    yb = x$trend["year_beta_pct", "mean"], yb_lo = x$trend["year_beta_pct", "q025"], yb_hi = x$trend["year_beta_pct", "q975"],
    tvb = x$trend["total_var_beta_pct", "mean"], tvb_lo = x$trend["total_var_beta_pct", "q025"], tvb_hi = x$trend["total_var_beta_pct", "q975"],
    th1 = x$theta1["mean"], th1_lo = x$theta1["q025"], th1_hi = x$theta1["q975"],
    yb_rhat = g("year_beta", "max_rhat"), yb_ess = g("year_beta", "min_ess"), th1_rhat = g("theta1", "max_rhat"),
    feat_tr = if (!is.null(x$feat)) x$feat[1, "mean"] else NA, feat_tr_lo = if (!is.null(x$feat)) x$feat[1, "q025"] else NA, feat_tr_hi = if (!is.null(x$feat)) x$feat[1, "q975"] else NA,
    feat_unk = if (!is.null(x$feat)) x$feat[2, "mean"] else NA, feat_unk_lo = if (!is.null(x$feat)) x$feat[2, "q025"] else NA, feat_unk_hi = if (!is.null(x$feat)) x$feat[2, "q975"] else NA,
    row.names = NULL)
}
R <- do.call(rbind, rows); R$species <- sub("_v[0-9a-z]+_v3_win5_.*", "", R$run); R$version <- sub(".*_win5_", "", R$run)
R$width <- R$yb_hi - R$yb_lo
num <- sapply(R, is.numeric); R[num] <- lapply(R[num], round, 3)
R <- R[order(R$species, R$version, R$set), ]
write.csv(R, out, row.names = FALSE)
print(R[, c("set", "species", "version", "chains", "n", "yb", "yb_lo", "yb_hi", "width", "th1", "th1_lo", "th1_hi", "yb_rhat", "yb_ess", "th1_rhat")], row.names = FALSE)
cat("\nfeature type (feat_beta, cloglog detection scale; reference none):\n")
print(R[!is.na(R$feat_tr), c("set", "species", "version", "feat_tr", "feat_tr_lo", "feat_tr_hi", "feat_unk", "feat_unk_lo", "feat_unk_hi")], row.names = FALSE)
cat("\nitem 3 correlations:\n"); for (f in list.files(src[["r3"]], "[.]rds$", full.names = TRUE)) { x <- readRDS(f); if (!is.null(x$cors)) { cat(x$run, ": log_pop~log_pop_sq", round(x$cors$log_pop__log_pop_sq, 3), "; MWMT_effect~CWD", paste(names(x$cors$MWMT_effect__CWD), round(x$cors$MWMT_effect__CWD, 3), collapse = " "), "; MWMT~MCMT pooled", round(x$cors$MWMT_MCMT_pooled_within, 3), "\n") } }
