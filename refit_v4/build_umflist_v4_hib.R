#!/usr/bin/env Rscript
# =============================================================================
# build_umflist_v4_hib.R -- (fork of build_umflist_v4.R) the v4 camera record with HIBERNATION WINDOWS (Roland 2026-12-07)
# for five species ONLY: camera-days in the species' window months (by deployment latitude) are DROPPED, the 10-day
# detection windows are re-formed from the remaining inner days of each deployment (consecutive kept days, full
# windows only, as 01_Prep_UMFs.R), and a deployment left with no full window is dropped. Windows (source table
# raw_cam_data_v4/hibernation_monthly_detection_rates_v4.csv; bands are [lo, hi) in degrees N):
#   eastern_chipmunk            Dec-Apr everywhere
#   groundhog (woodchuck)       <44 Nov-Feb; >=44 Oct-Mar
#   american_black_bear         <32 Jan-Feb; 32-44 Dec-Mar; >=44 Nov-Mar
#   california_ground_squirrel  <32 none; 32-36 Nov-Dec; 36-40 none; 40-44 Nov-Feb; >=44 Oct-Mar
#   rock_squirrel               <32 Dec-Feb; 32-40 none; >=40 Nov-Apr
# The output holds ONLY these five species (every other species keeps umflist_v4). Also writes per-deployment
# day/detection counts before and after (<OUT>_hib_deployments.csv) for the removal report.
# ---- original header follows ----
# build_umflist_v4.R -- the v4 camera record in umflist form (Roland 2026-12-03, item 4).
# Reads ONLY the v4 dataset (raw_cam_data_v4/): combined_deployments_v4.csv, combined_sequences_v4.csv.gz and
# detection_covariates_v4_std_v2.csv. Never reads the old combined_deployments_all.csv.
#
# EMBARGO GUARD (item 2): stops if any deployment has access embargoed_after_2026 or embargo_undated unless its
# access_note marks Snapshot USA 2025 (our own project, included by Roland). Counts written to the log.
#
# Detection windows: EXACTLY 01_Prep_UMFs.R's construct_detection_histories() (B. Wagler), as verified cell for cell
# by fleet_union_prep/rebuild_detections.R: uid = project___deployment; deployments with 10-100 inner days (start and
# end day excluded); days grouped into consecutive 10-day windows, only full windows kept; a window is 1 if any
# sequence of the species starts on one of its days; yday = day of year of the window's first day,
# yday_scaled = (yday - mean) / sd over every window of every deployment.
# Differences from 01_Prep_UMFs.R (all on purpose):
#   * species = every camera name the crosswalk lists (fleet_union_prep/camera_name_map.csv), as umflist_v2;
#   * a uid that still repeats after distinct() (same project + deployment name at different coordinates or dates)
#     is ambiguous for joining sequences, so ALL its rows are dropped (count logged);
#   * detection covariates from detection_covariates_v4_std_v2.csv (joined on uid + coordinates):
#       canopy_height_scaled = GLAD 2019 canopy, standardised on the v4 deployments;
#       log_roaddist_scaled  = LOG distance to GRIP4 road, standardised on the v4 deployments. In umflist the field of
#       this name held the LINEAR distance (name swap, 01_Prep_UMFs.R lines 276-278); v4 puts the log in it, so the
#       unchanged pipeline (which reads log_roaddist_scaled) now uses log distance, as Roland decided.
#     Per window as in 01_Prep_UMFs.R: the deployment's value in its windows, NA beyond.
# Output: <OUT> (default /share-bound local file refit_v4/umflist_v4.RDS; refused if it exists): named list keyed by
# the crosswalk wi_name, each element carrying attributes y, siteCovs, obsCovs (prep_camera_sites.R reads them as
# attributes); attr "wi_names_used", "provenance". Plus umflist_v4_summary.csv.
# Usage: Rscript build_umflist_v4.R [out.RDS]
# =============================================================================
suppressMessages(library(data.table))
D  <- "/Users/rwkays/claude_code/data_integration_arielle/raw_cam_data_v4"
FU <- "/Users/rwkays/claude_code/data_integration_arielle/prototype_spatial_trend/fleet_union_prep"
OUT <- commandArgs(TRUE)[1]; if (is.na(OUT)) OUT <- "/Users/rwkays/claude_code/data_integration_arielle/prototype_spatial_trend/refit_v4/umflist_v4_hib.RDS"
SUM <- sub("\\.RDS$", "_summary.csv", OUT); DEPS <- sub("\\.RDS$", "_hib_deployments.csv", OUT)
if (file.exists(OUT) || file.exists(SUM) || file.exists(DEPS)) stop("exists, refusing to overwrite: ", OUT)

dep <- fread(file.path(D, "combined_deployments_v4.csv"), colClasses = list(character = c("project_id", "deployment_id", "subproject_name", "site_name")))
# ---- embargo guard -------------------------------------------------------------------------------------------
ac <- dep[, .N, by = access]; cat("access:\n"); print(ac)
emb <- dep[access %in% c("embargoed_after_2026", "embargo_undated")]
ok_snap <- grepl("Snapshot USA 2025", emb$access_note)
cat(sprintf("EMBARGO GUARD: embargoed_after_2026 %d, embargo_undated %d; of these marked Snapshot USA 2025 %d\n",
            dep[access == "embargoed_after_2026", .N], dep[access == "embargo_undated", .N], sum(ok_snap)))
if (any(!ok_snap)) stop("EMBARGO GUARD: ", sum(!ok_snap), " embargoed deployments not marked Snapshot USA 2025 -- stop")

# ---- deployments, as 01_Prep_UMFs.R ---------------------------------------------------------------------------
dep[, start_date := as.Date(substr(start_date, 1, 10))]; dep[, end_date := as.Date(substr(end_date, 1, 10))]
dep <- dep[!is.na(start_date)]
dep <- unique(dep)
dep[, uid := paste(project_id, deployment_id, sep = "___")]
dup <- dep[, .N, by = uid][N > 1, uid]
cat("uids repeating after distinct():", length(dup), "(", dep[uid %in% dup, .N], "rows) -- dropped as ambiguous\n")
n_dup_rows <- dep[uid %in% dup, .N]; dep <- dep[!uid %in% dup]
dep[, inner_days := as.integer(end_date - start_date - 1)]
n_all <- nrow(dep); dep <- dep[inner_days >= 10 & inner_days <= 100]
cat("deployments:", n_all, "; with 10-100 inner days:", nrow(dep), "\n")

valid_days <- dep[, .(date = seq(start_date + 1, end_date - 1, by = "1 day")), by = .(uid)]
valid_days[, day_index := seq_len(.N), by = uid]
valid_days[, window := (day_index - 1) %/% 10 + 1]
vw <- valid_days[, .N, by = .(uid, window)][N == 10]
valid_days <- merge(valid_days, vw[, .(uid, window)], by = c("uid", "window"))
J <- max(valid_days$window); uids <- dep$uid
stopifnot(all(uids %in% valid_days$uid))           # 10+ inner days always gives >= 1 full window
master <- unique(valid_days[, .(uid, window)])[, row := match(uid, uids)]
cat("windows per deployment: max", J, "; deployment-windows", nrow(master), "\n")

# ---- detections --------------------------------------------------------------------------------------------
sq <- fread(cmd = paste("gzcat", shQuote(file.path(D, "combined_sequences_v4.csv.gz"))),
            select = c("project_id", "deployment_id", "genus", "species", "start_time", "event_basis"),
            colClasses = list(character = c("project_id", "deployment_id")))
sq[, uid := paste(project_id, deployment_id, sep = "___")]; sq <- sq[uid %in% uids]
sq[, sciname := paste(genus, species)]; sq[, date := as.Date(substr(start_time, 1, 10))]
det_win <- unique(merge(unique(sq[, .(uid, sciname, date)]), valid_days[, .(uid, date, window)], by = c("uid", "date"))[, .(uid, window, sciname)])
cat("sequences on kept deployments:", nrow(sq), "; by event_basis:\n"); print(sq[, .N, by = event_basis])

wn <- paste0("win_", seq_len(J))
build_y <- function(names) {
  y <- matrix(NA_integer_, length(uids), J, dimnames = list(uids, wn))
  y[cbind(master$row, master$window)] <- 0L
  h <- unique(det_win[sciname %in% names, .(uid, window)])
  if (nrow(h)) y[cbind(match(h$uid, uids), h$window)] <- 1L
  y
}

# ---- covariates ----------------------------------------------------------------------------------------------
yi <- valid_days[, .SD[which.min(day_index)], by = .(uid, window)]
ymat <- matrix(NA_real_, length(uids), J); ymat[cbind(match(yi$uid, uids), yi$window)] <- as.integer(format(yi$date, "%j"))
ym <- mean(ymat, na.rm = TRUE); ys <- sd(as.vector(ymat), na.rm = TRUE)
cv <- fread(file.path(D, "detection_covariates_v4_std_v2.csv"), colClasses = list(character = c("project_id", "deployment_id")))
stopifnot(identical(unique(cv$canopy_source), "canopy_glad2019_m"))
ck <- function(x) paste(x$project_id, x$deployment_id, sprintf("%.6f", x$latitude), sprintf("%.6f", x$longitude))
cv <- unique(cv, by = c("project_id", "deployment_id", "latitude", "longitude"))
m <- match(ck(dep), ck(cv)); if (anyNA(m)) stop(sum(is.na(m)), " deployments without detection covariates")
fill_win <- function(v) { z <- matrix(v, length(uids), J); z[is.na(ymat)] <- NA; z }
canopy <- fill_win(cv$canopy_height_scaled[m]); lroad <- fill_win(cv$log_roaddist_scaled[m])
obs <- data.frame(canopy_height_scaled = as.vector(t(canopy)), log_roaddist_scaled = as.vector(t(lroad)),
                  yday = as.vector(t(ymat)), yday_scaled = as.vector(t((ymat - ym) / ys)))   # site-major, as unmarked
site <- data.frame(project_id = dep$project_id, subproject_name = dep$subproject_name, deployment_id = dep$deployment_id,
                   longitude = dep$longitude, latitude = dep$latitude, year = as.integer(dep$year), stringsAsFactors = FALSE)
stopifnot(!anyNA(site$year), nrow(obs) == length(uids) * J)

# ---- species: hibernation windows ------------------------------------------------------------------------------
HIB <- list(
  eastern_chipmunk = function(lat, m) m %in% c(12, 1:4),
  groundhog = function(lat, m) ifelse(lat < 44, m %in% c(11, 12, 1, 2), m %in% c(10:12, 1:3)),
  american_black_bear = function(lat, m) ifelse(lat < 32, m %in% 1:2, ifelse(lat < 44, m %in% c(12, 1:3), m %in% c(11, 12, 1:3))),
  california_ground_squirrel = function(lat, m) ifelse(lat < 32, FALSE, ifelse(lat < 36, m %in% 11:12, ifelse(lat < 40, FALSE,
                                 ifelse(lat < 44, m %in% c(11, 12, 1, 2), m %in% c(10:12, 1:3))))),
  rock_squirrel = function(lat, m) ifelse(lat < 32, m %in% c(12, 1, 2), ifelse(lat < 40, FALSE, m %in% c(11, 12, 1:4))))
cw <- fread(file.path(FU, "species_name_crosswalk.csv")); nm <- fread(file.path(FU, "camera_name_map.csv"))
stopifnot(all(names(HIB) %in% cw$species))
all_days <- dep[, .(date = seq(start_date + 1, end_date - 1, by = "1 day")), by = .(uid)]      # every inner day
all_days <- merge(all_days, dep[, .(uid, lat = latitude, year = as.integer(year))], by = "uid")
base_full <- merge(all_days, valid_days[, .(uid, date)], by = c("uid", "date"))                     # days in full windows, no hib
u <- list(); used <- list(); sm <- list(); dl <- list()
for (sp in names(HIB)) {
  k <- cw[species == sp, wi_name]; nms <- unique(nm[species == sp, sciname]); if (!length(nms)) nms <- k
  ad <- copy(all_days)[, hib := HIB[[sp]](lat, as.integer(format(date, "%m")))]
  vd <- ad[!(hib)][order(uid, date)]
  vd[, day_index := seq_len(.N), by = uid]; vd[, window := (day_index - 1) %/% 10 + 1]
  w <- vd[, .N, by = .(uid, window)][N == 10]; vd <- merge(vd, w[, .(uid, window)], by = c("uid", "window"))
  uk <- dep$uid[dep$uid %in% vd$uid]; Jk <- max(vd$window)
  mk <- unique(vd[, .(uid, window)])[, row := match(uid, uk)]
  hits <- unique(sq[sciname %in% nms, .(uid, date)])
  dw <- unique(merge(hits, vd[, .(uid, date, window)], by = c("uid", "date"))[, .(uid, window)])
  y <- matrix(NA_integer_, length(uk), Jk, dimnames = list(uk, paste0("win_", seq_len(Jk))))
  y[cbind(mk$row, mk$window)] <- 0L; if (nrow(dw)) y[cbind(match(dw$uid, uk), dw$window)] <- 1L
  yi <- vd[, .SD[which.min(day_index)], by = .(uid, window)]
  ym_k <- matrix(NA_real_, length(uk), Jk); ym_k[cbind(match(yi$uid, uk), yi$window)] <- as.integer(format(yi$date, "%j"))
  di <- match(uk, dep$uid); mm <- m[di]
  fw <- function(v) { z <- matrix(v, length(uk), Jk); z[is.na(ym_k)] <- NA; z }
  obs_k <- data.frame(canopy_height_scaled = as.vector(t(fw(cv$canopy_height_scaled[mm]))), log_roaddist_scaled = as.vector(t(fw(cv$log_roaddist_scaled[mm]))),
                      yday = as.vector(t(ym_k)), yday_scaled = as.vector(t((ym_k - ym) / ys)))   # SAME yday scaling as umflist_v4
  site_k <- site[di, ]
  u[[k]] <- structure(list(), y = y, siteCovs = site_k, obsCovs = obs_k); used[[k]] <- nms
  # per-deployment accounting: days in full windows and species detection days, before (umflist_v4) and after
  bf <- base_full[, .(days_before = .N), by = uid]; af <- vd[, .(days_after = .N), by = uid]
  hb <- ad[, .(inner_days = .N, hib_days = sum(hib)), by = .(uid, year, lat)]
  dd <- unique(merge(hits, valid_days[, .(uid, date)], by = c("uid", "date")))[, .(det_days_before = .N), by = uid]
  da <- unique(merge(hits, vd[, .(uid, date)], by = c("uid", "date")))[, .(det_days_after = .N), by = uid]
  dws <- unique(det_win[sciname %in% nms, .(uid, window)])[, .(det_windows_before = .N), by = uid]
  dwa <- dw[, .(det_windows_after = .N), by = uid]
  D <- Reduce(function(a, b) merge(a, b, by = "uid", all.x = TRUE), list(hb, bf, af, dd, da, dws, dwa))
  for (cc in setdiff(names(D), c("uid", "year", "lat"))) set(D, which(is.na(D[[cc]])), cc, 0L)
  D[, `:=`(species = sp, project_id = sub("___.*", "", uid), deployment_id = sub("^.*?___", "", uid))]; dl[[sp]] <- D
  sm[[sp]] <- data.table(species = sp, wi_name = k, deployments_before = length(uids), deployments_after = length(uk),
    days_before = sum(D$days_before), days_after = sum(D$days_after), det_days_before = sum(D$det_days_before),
    det_days_after = sum(D$det_days_after), det_windows_before = sum(D$det_windows_before), det_windows_after = sum(D$det_windows_after),
    detecting_deps_before = sum(D$det_windows_before > 0), detecting_deps_after = sum(D$det_windows_after > 0), J = Jk)
  cat(sp, ": deployments", length(uids), "->", length(uk), "; days in windows", sum(D$days_before), "->", sum(D$days_after), "\n")
}
attr(u, "wi_names_used") <- used
attr(u, "provenance") <- sprintf("build_umflist_v4_hib.R %s: hibernation windows (Roland 2026-12-07) for %s; days dropped by month x deployment latitude, windows re-formed from kept days; base as umflist_v4 (embargo guard passed; %d ambiguous-uid rows dropped); yday scaling mean %.4f sd %.4f (umflist_v4's)",
                                 format(Sys.time()), paste(names(HIB), collapse = ", "), n_dup_rows, ym, ys)
sm <- rbindlist(sm); print(sm)
saveRDS(u, OUT); fwrite(sm, SUM); fwrite(rbindlist(dl, fill = TRUE), DEPS); cat("wrote", OUT, "\n", attr(u, "provenance"), "\n")
