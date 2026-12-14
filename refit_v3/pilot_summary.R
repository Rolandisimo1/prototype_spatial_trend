#!/usr/bin/env Rscript
# =============================================================================
# pilot_summary.R -- REFIT v3 pilot: summarise ONE run (species x version) from its 12 chains, on Hazel.
# Usage: Rscript pilot_summary.R <run token, e.g. coyote_v2u_v3_win5_b>
# Reads  /share/rwkays/rwkays/refit_v3/HPC_r2/<run>/chain_<run>_<k>_single.RDS (k = 1..12; read-only)
# Writes /share/rwkays/rwkays/refit_v3/pilot_summary/<run>.rds (refuses to overwrite) -- small, pulled to the laptop.
#
# year_beta : full draws (12 x 150,000). %/yr = 100 * (exp(year_beta / YEAR_SD) - 1), YEAR_SD = the bundle's shared
#             calendar-year SD (1.581 for the 2021-2025 window); read from the bundle's $scales, not assumed.
#             Also total_var_beta (iNat-side) for reference -- year_beta is the reportable trend.
# theta1    : full draws (joint versions only).
# Convergence: rank-normalised split R-hat and bulk ESS (posterior package) for EVERY monitored column that varies,
#             on draws thinned by 10 (15,000 per chain; thinning by 10 changes bulk ESS of these slowly mixing
#             chains very little, and keeps memory to ~4 GB). Constant columns are skipped and counted.
# Fields    : per cell100, posterior correlation of MWMT_effect and MCMT_effect across draws; pooled within-cell
#             correlation; R-hat / ESS summaries for MWMT_effect, MCMT_effect, link_occ_intercept.
# =============================================================================
suppressPackageStartupMessages(library(posterior))
run <- commandArgs(TRUE)[1]; stopifnot(nzchar(run))
R3 <- "/share/rwkays/rwkays/refit_v3"
# 2026-12-07: RUN_ROOT / SUMMARY_DIR env (defaults = the v3 pilot) so the v4 pilot (HPC_v4) uses the same code;
# MIN_CHAINS (default 12) lets a run with a missing chain be summarised (v4 deer camonly: 11 of 12), recorded in meta.
RD <- file.path(Sys.getenv("RUN_ROOT", file.path(R3, "HPC_r2")), run)
OD <- Sys.getenv("SUMMARY_DIR", file.path(R3, "pilot_summary")); dir.create(OD, showWarnings = FALSE)
out <- file.path(OD, paste0(run, ".rds")); if (file.exists(out)) stop("exists, refusing to overwrite: ", out)
fs <- file.path(RD, sprintf("chain_%s_%d_single.RDS", run, 1:12)); miss <- fs[!file.exists(fs)]
if (12 - length(miss) < as.integer(Sys.getenv("MIN_CHAINS", "12"))) stop(length(miss), " chain files missing, e.g. ", miss[1])
if (length(miss)) cat("NOTE: summarising", 12 - length(miss), "of 12 chains; missing:", basename(miss), "\n")
fs <- fs[file.exists(fs)]
inp <- readRDS(file.path(RD, paste0("input_data_", run, ".RDS")))
ysd <- unname(inp$scales$year$cam[2])                 # $scales$year = list(cam = c(centre, sd), inat = c(centre, sd))
stopifnot(is.numeric(ysd), length(ysd) == 1, ysd > 0, isTRUE(all.equal(ysd, unname(inp$scales$year$inat[2]))))
THIN <- 10
full <- list(); thin <- list(); meta <- list()
for (k in seq_along(fs)) {
  x <- readRDS(fs[k]); s <- x$samples
  keep_full <- intersect(c("year_beta", "total_var_beta", "year_var", "theta1"), colnames(s))
  full[[k]] <- s[, keep_full, drop = FALSE]
  thin[[k]] <- s[seq(THIN, nrow(s), by = THIN), , drop = FALSE]
  meta[[k]] <- c(chain = as.integer(sub(".*_(\\d+)_single.RDS$", "\\1", fs[k])), n = nrow(s), nburnin = x$nburnin, finished = x$finished_at)
  rm(x, s); gc(FALSE); cat("read chain", k, format(Sys.time()), "\n")
}
cn <- colnames(thin[[1]]); stopifnot(all(vapply(thin, function(m) identical(colnames(m), cn), TRUE)))
## convergence over every varying column
dr <- function(col) sapply(thin, function(m) m[, col])            # iterations x chains
v <- vapply(cn, function(col) { a <- dr(col); if (diff(range(a)) == 0) return(c(NA, NA)) ; c(rhat(a), ess_bulk(a)) }, c(0, 0))
conv <- data.frame(param = cn, rhat = v[1, ], ess_bulk = v[2, ], row.names = NULL)
conv$group <- sub("\\[.*", "", conv$param)
## trend + theta1 from full draws
pc <- function(b) 100 * (exp(b / ysd) - 1)
summ <- function(col, f = identity) { d <- unlist(lapply(full, function(m) m[, col])); y <- f(d)
  c(mean = mean(y), q025 = unname(quantile(y, .025)), q975 = unname(quantile(y, .975)), p_pos = mean(d > 0)) }
trend <- rbind(year_beta_pct = summ("year_beta", pc),
               total_var_beta_pct = if ("total_var_beta" %in% colnames(full[[1]])) summ("total_var_beta", pc) else NA)
th1 <- if ("theta1" %in% cn && !is.na(conv$rhat[conv$param == "theta1"])) summ("theta1") else NULL
## climate fields (per cell100)
fields <- NULL
mw <- grep("^MWMT_effect\\[", cn, value = TRUE); mc <- sub("^MWMT", "MCMT", mw)
if (length(mw) && all(mc %in% cn)) {
  W <- do.call(rbind, lapply(thin, function(m) m[, mw, drop = FALSE])); C <- do.call(rbind, lapply(thin, function(m) m[, mc, drop = FALSE]))
  r_cell <- vapply(seq_along(mw), function(j) suppressWarnings(cor(W[, j], C[, j])), 0)
  Wd <- sweep(W, 2, colMeans(W)); Cd <- sweep(C, 2, colMeans(C))
  fields <- list(r_cell = r_cell, r_pooled_within = sum(Wd * Cd) / sqrt(sum(Wd^2) * sum(Cd^2)),
                 r_of_means = cor(colMeans(W), colMeans(C)), n_cell = length(mw))
  rm(W, C, Wd, Cd)
}
by_group <- do.call(rbind, lapply(split(conv, conv$group), function(g) data.frame(group = g$group[1], n = nrow(g),
  n_const = sum(is.na(g$rhat)), share_rhat_gt_1.05 = mean(g$rhat > 1.05, na.rm = TRUE), max_rhat = max(g$rhat, na.rm = TRUE),
  share_ess_lt_100 = mean(g$ess_bulk < 100, na.rm = TRUE), min_ess = min(g$ess_bulk, na.rm = TRUE))))
saveRDS(list(run = run, year_sd = ysd, thin = THIN, meta = do.call(rbind, meta), trend = trend, theta1 = th1,
             conv = conv, by_group = by_group, fields = fields, made = format(Sys.time())), out)
cat("wrote", out, "\n"); print(trend); print(th1)
cat("varying params", sum(!is.na(conv$rhat)), " R-hat > 1.05:", sum(conv$rhat > 1.05, na.rm = TRUE),
    " min ESS:", round(min(conv$ess_bulk, na.rm = TRUE)), conv$param[which.min(conv$ess_bulk)], "\n")
