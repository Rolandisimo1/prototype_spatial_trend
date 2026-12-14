#!/usr/bin/env Rscript
# cam_moments_l48.R -- real camera detection moments per lower-48 species, from the fleet camera data
# (raw_cam_data, 2025-08-23 build; the WI-only deployments carry no detections in this file).
# Per site-year (deployments pooled, nights capped at 365, as in build_inputs_l48.R), 2016-2025, inside the range:
#   m1 = share of site-years with >= 1 detection night;  m2 = detection nights / camera nights.
# These two moments calibrate the RN truth (mean site abundance and per-individual nightly detection r).
suppressPackageStartupMessages(library(data.table))
DA <- "/Users/rwkays/claude_code/data_integration_arielle"; SS <- file.path(DA, "stream_sims_wt/stream_sims")
spp <- c(coyote = "Coyote", `white-tailed_deer` = "White-tailed Deer", eastern_gray_squirrel = "Eastern Gray Squirrel",
         bobcat = "Bobcat", fisher = "Fisher")
dep <- fread(file.path(DA, "raw_cam_data/combined_deployments_all.csv"))
seq <- fread(file.path(DA, "raw_cam_data/combined_sequences_all.csv"), select = c("project_id", "deployment_id", "common_name", "start_time"))
cat("common names present:", paste(intersect(spp, unique(seq$common_name)), collapse = "; "), "\n")
stopifnot(all(spp %in% unique(seq$common_name)))
seq[, night := as.Date(substr(start_time, 1, 10))]
out <- rbindlist(lapply(names(spp), function(sp) {
  inp <- readRDS(file.path(SS, "inputs", paste0(sp, "_l48.rds")))
  d <- dep[year %in% inp$years]
  d[, site := paste(project_id, site_name)]
  # keep fleet sites that are in the species' camera table (in range, in window)
  d <- d[site %in% inp$cam$site]
  dn <- unique(seq[common_name == spp[[sp]], .(project_id = as.character(project_id), deployment_id, night)])
  d[, project_id := as.character(project_id)]
  det <- dn[d[, .(project_id, deployment_id, site, year)], on = .(project_id, deployment_id), nomatch = 0L]
  det <- unique(det[, .(site, year, night)])[, .(det_nights = .N), by = .(site, year)]
  sy <- d[, .(nights = pmin(sum(survey_nights, na.rm = TRUE), 365)), by = .(site, year)]
  sy <- merge(sy, det, by = c("site", "year"), all.x = TRUE); sy[is.na(det_nights), det_nights := 0]
  sy[, det_nights := pmin(det_nights, nights)]
  data.table(species = sp, site_years = nrow(sy), m1 = mean(sy$det_nights > 0), m2 = sum(sy$det_nights) / sum(sy$nights),
             mean_nights = mean(sy$nights))
}))
print(out); fwrite(out, file.path(SS, "design/cam_moments_l48.csv"))
