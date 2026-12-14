#!/usr/bin/env Rscript
# =============================================================================
# check_r3_summary.R -- item 3 check run (root HPC_r3): summarise ONE run from all its chain files, on Hazel.
# (adapted from pilot_summary.R; chains: coyote/deer c 4 x 40,000 after 10,000 burn-in; camonly 4 x 150,000;
#  CGS c and camonly 12 x 150,000.)
# Usage: Rscript check_r3_summary.R <run token, e.g. coyote_v2u_v3_win5_c>
# Writes /share/rwkays/rwkays/refit_v3/check_r3_summary/<run>.rds (refuses to overwrite).
# Contents: year_beta / total_var_beta as %/yr (YEAR_SD from the bundle), theta1, feat_beta (detection, link scale),
#   R-hat / bulk ESS (draws thinned by 10) for every varying column, year_beta draws thinned by 10 (for the joint vs
#   camera-only gap), posterior correlations occ_beta[log_pop]-occ_beta[log_pop_sq], and MWMT_effect (per cell100)
#   with occ_beta[CWD] (per cell and pooled within cell), plus MWMT-MCMT as in pilot_summary.R.
# =============================================================================
suppressPackageStartupMessages(library(posterior))
run <- commandArgs(TRUE)[1]; stopifnot(nzchar(run))
R3 <- "/share/rwkays/rwkays/refit_v3"; RD <- file.path(R3, "HPC_r3", run)
OD <- file.path(R3, "check_r3_summary"); dir.create(OD, showWarnings = FALSE)
out <- file.path(OD, paste0(run, ".rds")); if (file.exists(out)) stop("exists, refusing to overwrite: ", out)
fs <- sort(Sys.glob(file.path(RD, sprintf("chain_%s_*_single.RDS", run)))); stopifnot(length(fs) %in% c(4, 12))
inp <- readRDS(file.path(RD, paste0("input_data_", run, ".RDS")))
ysd <- unname(inp$scales$year$cam[2])
stopifnot(is.numeric(ysd), length(ysd) == 1, ysd > 0, isTRUE(all.equal(ysd, unname(inp$scales$year$inat[2]))))
# occ_beta column names: the occ_covars matrix stored in the bundle (search the list); else the v3 static order
find_cn <- function(x, depth = 0) { if (depth > 4 || !is.list(x)) return(NULL)
  if (!is.null(x$occ_covars) && !is.null(colnames(x$occ_covars))) return(colnames(x$occ_covars))
  for (e in x) { r <- find_cn(e, depth + 1); if (!is.null(r)) return(r) }; NULL }
occ_names <- find_cn(inp); src <- "bundle"
if (is.null(occ_names)) { occ_names <- c("log_pop", "log_pop_sq", "ag", "deciduous", "evergreen", "mixed", "rugged", "CWD",
  "log_dist_water", "wetland", "pa_strict", "water_x_cwd", "forest_x_mwmt"); src <- "v3 static order (not found in bundle)" }
THIN <- 10; full <- list(); thin <- list(); meta <- list()
for (k in seq_along(fs)) {
  x <- readRDS(fs[k]); s <- x$samples
  full[[k]] <- s[, intersect(c("year_beta", "total_var_beta", "year_var", "theta1", grep("^feat_beta", colnames(s), value = TRUE)), colnames(s)), drop = FALSE]
  thin[[k]] <- s[seq(THIN, nrow(s), by = THIN), , drop = FALSE]
  meta[[k]] <- c(chain = k, n = nrow(s), nburnin = x$nburnin, finished = x$finished_at)
  rm(x, s); gc(FALSE); cat("read", basename(fs[k]), format(Sys.time()), "\n")
}
cn <- colnames(thin[[1]]); stopifnot(all(vapply(thin, function(m) identical(colnames(m), cn), TRUE)))
dr <- function(col) sapply(thin, function(m) m[, col])
v <- vapply(cn, function(col) { a <- dr(col); if (diff(range(a)) == 0) return(c(NA, NA)); c(rhat(a), ess_bulk(a)) }, c(0, 0))
conv <- data.frame(param = cn, rhat = v[1, ], ess_bulk = v[2, ], row.names = NULL); conv$group <- sub("\\[.*", "", conv$param)
pc <- function(b) 100 * (exp(b / ysd) - 1)
summ <- function(col, f = identity) { d <- unlist(lapply(full, function(m) m[, col])); y <- f(d)
  c(mean = mean(y), q025 = unname(quantile(y, .025)), q975 = unname(quantile(y, .975)), p_pos = mean(d > 0)) }
trend <- rbind(year_beta_pct = summ("year_beta", pc), total_var_beta_pct = if ("total_var_beta" %in% colnames(full[[1]])) summ("total_var_beta", pc) else NA)
th1 <- if ("theta1" %in% cn && !is.na(conv$rhat[conv$param == "theta1"])) summ("theta1") else NULL
fb <- grep("^feat_beta", colnames(full[[1]]), value = TRUE)
feat <- if (length(fb)) t(sapply(fb, summ)) else NULL
yb_draws <- unlist(lapply(thin, function(m) m[, "year_beta"]))
## posterior correlations
ob <- function(nm) { j <- match(nm, occ_names); if (is.na(j)) return(NULL); col <- sprintf("occ_beta[%d]", j); if (!col %in% cn) return(NULL)
  unlist(lapply(thin, function(m) m[, col])) }
lp <- ob("log_pop"); lp2 <- ob("log_pop_sq"); cwd <- ob("CWD")
cors <- list(occ_names_source = src, occ_names = occ_names,
             log_pop__log_pop_sq = if (!is.null(lp) && !is.null(lp2)) cor(lp, lp2) else NA)
mw <- grep("^MWMT_effect\\[", cn, value = TRUE)
if (length(mw) && !is.null(cwd)) {
  W <- do.call(rbind, lapply(thin, function(m) m[, mw, drop = FALSE]))
  r_cell <- vapply(seq_along(mw), function(j) suppressWarnings(cor(W[, j], cwd)), 0)
  cors$MWMT_effect__CWD <- c(median_cell = median(r_cell, na.rm = TRUE), q10 = unname(quantile(r_cell, .1, na.rm = TRUE)),
    q90 = unname(quantile(r_cell, .9, na.rm = TRUE)), max_abs = max(abs(r_cell), na.rm = TRUE),
    mean_field = cor(rowMeans(W), cwd), n_cell = length(mw))
  mc <- sub("^MWMT", "MCMT", mw)
  if (all(mc %in% cn)) { C <- do.call(rbind, lapply(thin, function(m) m[, mc, drop = FALSE]))
    Wd <- sweep(W, 2, colMeans(W)); Cd <- sweep(C, 2, colMeans(C)); cors$MWMT_MCMT_pooled_within <- sum(Wd * Cd) / sqrt(sum(Wd^2) * sum(Cd^2)); rm(C, Wd, Cd) }
  rm(W)
}
by_group <- do.call(rbind, lapply(split(conv, conv$group), function(g) data.frame(group = g$group[1], n = nrow(g),
  n_const = sum(is.na(g$rhat)), share_rhat_gt_1.05 = mean(g$rhat > 1.05, na.rm = TRUE), max_rhat = max(g$rhat, na.rm = TRUE),
  share_ess_lt_100 = mean(g$ess_bulk < 100, na.rm = TRUE), min_ess = min(g$ess_bulk, na.rm = TRUE))))
saveRDS(list(run = run, year_sd = ysd, thin = THIN, meta = do.call(rbind, meta), trend = trend, theta1 = th1, feat = feat,
             yb_draws = yb_draws, cors = cors, conv = conv, by_group = by_group, made = format(Sys.time())), out)
cat("wrote", out, "\n"); print(trend); print(th1); print(feat); str(cors)
