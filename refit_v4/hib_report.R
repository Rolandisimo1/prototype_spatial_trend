#!/usr/bin/env Rscript
# hib_report.R -- hibernation-window removal report for one species, restricted to deployments INSIDE the species'
# range (union_cell test, taken from the unwindowed v4 camera cache forSPO_v4/<sp>_4SPO.RDS), Roland 2026-12-07.
# Reads umflist_v4_hib_hib_deployments.csv (per-deployment counts from build_umflist_v4_hib.R). Reports, for the trend
# window: camera-days (days inside full 10-day windows), deployments and species detections (detection-days and
# detecting windows) removed; and per year 2021-2025 the share of in-range inner camera-days falling in the window.
# Usage: Rscript hib_report.R <sp> <year_start> <year_end> <wtag>  -> refit_v4/hib_report/<sp>_<wtag>.csv (+ _by_year)
suppressMessages(library(data.table))
a <- commandArgs(TRUE); sp <- a[1]; ys <- as.integer(a[2]); ye <- as.integer(a[3]); wt <- a[4]
R4 <- "/share/rwkays/rwkays/refit_v4"; OD <- file.path(R4, "hib_report"); dir.create(OD, showWarnings = FALSE)
o1 <- file.path(OD, sprintf("%s_%s.csv", sp, wt)); o2 <- file.path(OD, sprintf("%s_%s_by_year.csv", sp, wt))
if (file.exists(o1) || file.exists(o2)) stop("exists")
find_df <- function(x, d = 0) { if (is.data.frame(x) && all(c("project_id", "deployment_id", "year") %in% names(x))) return(x)
  if (!is.list(x) || d > 3) return(NULL); for (e in x) { r <- find_df(e, d + 1); if (!is.null(r)) return(r) }; NULL }
ref <- as.data.table(find_df(readRDS(file.path(R4, "forSPO_v4", paste0(sp, "_4SPO.RDS")))))
stopifnot(nrow(ref) > 0); ref <- unique(ref[, .(uid = paste(project_id, deployment_id, sep = "___"), year = as.integer(year))])
D <- fread(file.path(R4, "umflist_v4_hib_hib_deployments.csv"))[species == sp]
D <- merge(D, ref, by = c("uid", "year"))          # in range (and complete covariates) in the unwindowed build
cat(sp, ": in-range deployments matched", nrow(D), "of", nrow(ref), "in the unwindowed cache\n")
W <- D[year >= ys & year <= ye]
r <- W[, .(species = sp, window = wt, deployments_before = sum(days_before > 0), deployments_after = sum(days_after > 0),
           camera_days_before = sum(days_before), camera_days_after = sum(days_after),
           det_days_before = sum(det_days_before), det_days_after = sum(det_days_after),
           det_windows_before = sum(det_windows_before), det_windows_after = sum(det_windows_after),
           detecting_deps_before = sum(det_windows_before > 0), detecting_deps_after = sum(det_windows_after > 0))]
r[, `:=`(deployments_removed = deployments_before - deployments_after, camera_days_removed = camera_days_before - camera_days_after,
         det_days_removed = det_days_before - det_days_after, det_windows_removed = det_windows_before - det_windows_after,
         detecting_deps_removed = detecting_deps_before - detecting_deps_after)]
by <- D[year %in% 2016:2025, .(inner_camera_days = sum(inner_days), in_window = sum(hib_days), share_in_window = round(sum(hib_days) / sum(inner_days), 4)), by = year][order(year)]
by[, species := sp]; fwrite(r, o1); fwrite(by, o2); print(r); print(by)
