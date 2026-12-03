#!/usr/bin/env Rscript
# =============================================================================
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
OUT <- commandArgs(TRUE)[1]; if (is.na(OUT)) OUT <- "/Users/rwkays/claude_code/data_integration_arielle/prototype_spatial_trend/refit_v4/umflist_v4.RDS"
SUM <- sub("\\.RDS$", "_summary.csv", OUT)
if (file.exists(OUT) || file.exists(SUM)) stop("exists, refusing to overwrite: ", OUT)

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

# ---- species -------------------------------------------------------------------------------------------------
cw <- fread(file.path(FU, "species_name_crosswalk.csv")); nm <- fread(file.path(FU, "camera_name_map.csv"))
u <- list(); used <- list(); sm <- list()
for (i in seq_len(nrow(cw))) {
  sp <- cw$species[i]; k <- cw$wi_name[i]; nms <- unique(nm[species == sp, sciname]); if (!length(nms)) nms <- k
  y <- build_y(nms)
  u[[k]] <- structure(list(), y = y, siteCovs = site, obsCovs = obs); used[[k]] <- nms
  d <- rowSums(y, na.rm = TRUE) > 0
  sm[[sp]] <- data.table(species = sp, wi_name = k, names = paste(nms, collapse = " | "), deployments = length(uids),
                         detecting = sum(d), detecting_2021_2025 = sum(d & site$year %in% 2021:2025),
                         raw_detecting = uniqueN(sq[sciname %in% nms, uid]))
}
attr(u, "wi_names_used") <- used
attr(u, "provenance") <- sprintf("build_umflist_v4.R %s: v4 deployments %d (embargo guard passed; %d ambiguous-uid rows dropped), %d windows max, yday mean %.4f sd %.4f; canopy GLAD 2019, road LOG; names from camera_name_map.csv",
                                 format(Sys.time()), length(uids), n_dup_rows, J, ym, ys)
sm <- rbindlist(sm); print(sm[order(-detecting)])
saveRDS(u, OUT); fwrite(sm, SUM); cat("wrote", OUT, "\n", attr(u, "provenance"), "\n")
