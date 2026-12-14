#!/usr/bin/env Rscript
# =============================================================================
# coyote_urban_screen.R -- urban-rural screen for coyote on the v3 version-c bundle (2021-2025, campaign cells excluded
# from iNat), as the standard screen (stream_screen/screen_stream_gradient.R) but on the v3 window. National stratum only.
#   camera: glmer cbind(det, occ - det) ~ yr * hp + (1 + yr | cell50), cloglog
#   iNat  : glmer cnt ~ yr * hp + offset(log(eff)) + (1 + yr | cell50), Poisson
#   gradient = 100 * coef(yr:hp): percentage points of %/yr per +1 unit of hp.
# hp: the v3 bundle's pop50 (cell50 mean of clamped standardised log_pop, centred at the camera-site mean -- the iNat
#   population term's own covariate) averaged to cell100 and centred on the footprint mean; one value per cell100, used
#   by BOTH streams (camera deployment -> cell[i]; iNat cell50 -> inat_cell100).
# Implied urban-rural difference = gradient x (mean hp of the most-urban third of camera deployments - least-urban third).
# Drops (each refits both streams): (1) the ten most urban camera cell100s (highest hp among cell100s with camera
#   deployments; their iNat cell50s dropped too) -- Roland's request; (2) the ten cell50s with most camera deployments
#   (the standard concentration check), camera only.
# Writes /share/rwkays/rwkays/refit_v3/coyote_urban_screen/ (refused if it exists).
# =============================================================================
suppressMessages({library(data.table); library(lme4); library(terra)})
R3 <- "/share/rwkays/rwkays/refit_v3"; run <- "coyote_v2u_v3_win5_c"; OD <- file.path(R3, "coyote_urban_screen")
if (file.exists(OD)) stop("exists, refusing to reuse: ", OD); dir.create(OD)
b <- readRDS(file.path(R3, "HPC_r2", run, paste0("input_data_", run, ".RDS"))); cl <- b$constants_list
ysd <- unname(b$scales$year$cam[2]); yc <- unname(b$scales$year$cam[1])
fmt <- function(e, se) sprintf("%+.2f [%+.2f, %+.2f]", e, e - 1.96 * se, e + 1.96 * se)
pct <- function(x) 100 * (exp(x) - 1)

hp0 <- tapply(cl$pop50, cl$inat_cell100, mean)
hpb <- rep(NA_real_, cl$ncell100); hpb[as.integer(names(hp0))] <- as.numeric(hp0) - mean(hp0)

oc <- b$real_data$occ.covs; y <- b$real_data$y
stopifnot(nrow(y) == cl$nsite, all(c("longitude", "latitude", "project_id") %in% names(oc)))
g50 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid50.tif")
xy <- project(as.matrix(oc[, c("longitude", "latitude")]), from = "EPSG:4326", to = crs(g50))
cal <- round(cl$year_occ * ysd + yc)
dep <- data.table(cell50 = terra::extract(g50, xy)[, 1], c100 = cl$cell, year = cal, project = as.character(oc$project_id),
                  det = rowSums(y > 0, na.rm = TRUE), occ = rowSums(!is.na(y)))
n0 <- nrow(dep); dep <- dep[!is.na(cell50) & occ > 0]; cat("camera deployments", n0, "kept", nrow(dep), "\n")
dep[, hp := hpb[c100]]; dep[, yr := year - 2023]
if (anyNA(dep$hp)) { cat("deployments in a cell100 with no iNat cell50 (hp NA):", sum(is.na(dep$hp)), "-- dropped\n"); dep <- dep[!is.na(hp)] }

cells <- as.integer(rownames(b$inat_y)); yrs <- as.integer(colnames(b$inat_y)); G <- length(cells)
stopifnot(G == cl$ncell50)
inat <- data.table(cell50 = rep(cells, times = length(yrs)), c100 = rep(cl$inat_cell100, times = length(yrs)),
                   year = rep(yrs, each = G), cnt = as.vector(b$inat_y), eff = as.vector(b$inat_effort))
inat <- inat[!is.na(cnt) & !is.na(eff) & eff > 0]; inat[, hp := hpb[c100]]; inat[, yr := year - 2023]

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
grad_re <- function(d, cam) {
  s_hp <- sd(d$hp); d[, `:=`(yd = yr / 10, hs = hp / s_hp)]
  f <- if (cam) cbind(det, occ - det) ~ yd * hs + (1 + yd | cell50) else cnt ~ yd * hs + offset(log(eff)) + (1 + yd | cell50)
  fam <- if (cam) binomial(link = "cloglog") else poisson
  fit <- function(agq) tryCatch(suppressWarnings(suppressMessages(glmer(f, data = d, control = ctrl, family = fam, nAGQ = agq))), error = function(e) e)
  m <- fit(1L); note <- ""
  if (inherits(m, "error")) { note <- paste("full fit failed (", conditionMessage(m), "); nAGQ=0 used"); m <- fit(0L) }
  if (inherits(m, "error")) return(list(est = NA, se = NA, mean_trend = NA, note = conditionMessage(m)))
  cf <- fixef(m); V <- as.matrix(vcov(m)); k <- 100 / (10 * s_hp)
  est <- k * cf[["yd:hs"]]; se <- k * sqrt(V["yd:hs", "yd:hs"])
  if (is.finite(est) && abs(est) > 2 && 1.96 * se < 0.02 * abs(est)) note <- paste(note, "DEGENERATE FIT -- not an estimate")
  list(est = est, se = se, mean_trend = pct(cf[["yd"]] / 10), note = trimws(paste(note, if (isSingular(m)) "singular fit" else "")))
}
q3 <- quantile(dep$hp, c(1/3, 2/3)); spread <- mean(dep[hp > q3[2], hp]) - mean(dep[hp <= q3[1], hp])
cat("hp spread (urban third - rural third of camera deployments):", round(spread, 3), " SD of cell hp:", round(sd(unique(dep[, .(c100, hp)])$hp), 3), "\n")

row <- function(label, d, di) {
  gc_ <- if (!is.null(d)) grad_re(copy(d), TRUE) else NULL; gi_ <- if (!is.null(di)) grad_re(copy(di), FALSE) else NULL
  r <- data.table(set = label, cam_deployments = if (!is.null(d)) nrow(d) else NA, cam_detecting = if (!is.null(d)) sum(d$det > 0) else NA,
                  cam_cells50 = if (!is.null(d)) uniqueN(d$cell50) else NA, inat_cells50 = if (!is.null(di)) uniqueN(di$cell50) else NA,
                  inat_records = if (!is.null(di)) sum(di$cnt) else NA)
  if (!is.null(gc_)) r[, `:=`(cam_gradient = fmt(gc_$est, gc_$se), cam_implied_urban_minus_rural_pp = fmt(gc_$est * spread, gc_$se * spread),
                             cam_mean_trend_pct = round(gc_$mean_trend, 2), cam_note = gc_$note)]
  if (!is.null(gi_)) r[, `:=`(inat_gradient = fmt(gi_$est, gi_$se), inat_implied_urban_minus_rural_pp = fmt(gi_$est * spread, gi_$se * spread),
                             inat_mean_trend_pct = round(gi_$mean_trend, 2), inat_note = gi_$note)]
  if (!is.null(gc_) && !is.null(gi_) && is.finite(gc_$est) && is.finite(gi_$est)) {
    dd <- gi_$est - gc_$est; s <- sqrt(gc_$se^2 + gi_$se^2); lo <- dd - 1.96 * s; hi <- dd + 1.96 * s
    r[, `:=`(diff_inat_minus_cam = fmt(dd, s), agreement = if (lo > 0 || hi < 0) { if (sign(gc_$est) != sign(gi_$est)) "OPPOSE" else "DIFFER (magnitude)" } else
      if (lo <= -10 || hi >= 10) "NOT ASSESSED (difference interval spans 0 and +/-10)" else "AGREE")]
  }
  print(t(as.data.frame(r))); r
}
res <- list()
res[[1]] <- row("all", dep, inat)
urb <- unique(dep[, .(c100, hp)])[order(-hp)][1:10]
cat("\nten most urban camera cell100s:\n"); print(merge(urb, dep[, .(deployments = .N, detecting = sum(det > 0), projects = uniqueN(project)), by = c100], by = "c100")[order(-hp)])
res[[2]] <- row("drop 10 most urban cell100s", dep[!c100 %in% urb$c100], inat[!c100 %in% urb$c100])
top <- dep[, .(deployments = .N, detecting = sum(det > 0), projects = uniqueN(project), hp = hp[1]), by = cell50][order(-deployments)][1:10]
cat("\nten cell50s with most camera deployments:\n"); print(top)
res[[3]] <- row("drop 10 highest-deployment cell50s (camera)", dep[!cell50 %in% top$cell50], NULL)
pj <- dep[, .(ny = uniqueN(year)), by = project]
conf <- data.table(projects = nrow(pj), projects_spanning_2plus_years = pj[ny >= 2, .N],
                   year_hp_spearman = round(cor(dep$year, dep$hp, method = "spearman"), 3), hp_spread_urban_minus_rural = round(spread, 3))
print(conf)
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(OD, "coyote_urban_screen.csv")); fwrite(urb, file.path(OD, "top10_urban_cell100.csv"))
fwrite(top, file.path(OD, "top10_deployment_cell50.csv")); fwrite(conf, file.path(OD, "confounds.csv"))
cat("DONE\n")
