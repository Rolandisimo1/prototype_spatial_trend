#!/usr/bin/env Rscript
# cam_moments_l48_v4.R -- camera detection moments for the "public + released by end 2026" scenario (2026-12-03).
# Same definitions as cam_moments_l48.R (per site-year, deployments pooled, nights capped at 365, 2016-2025, sites in the
# species' camera table): m1 = share of site-years with >= 1 detection night; m2 = detection nights / camera nights.
# Differences: deployments and sequences from raw_cam_data_v4 (sequences keyed on genus + species, every camera name the
# fleet crosswalk lists, not on common name); sites from inputs_v4/<sp>_l48.rds. Writes design/cam_moments_l48_v4.csv.
suppressPackageStartupMessages(library(data.table))
DA <- "/Users/rwkays/claude_code/data_integration_arielle"; SS <- file.path(DA, "stream_sims_wt/stream_sims"); V4 <- file.path(DA, "raw_cam_data_v4")
OUT <- file.path(SS, "design/cam_moments_l48_v4.csv"); if (file.exists(OUT)) stop("exists: ", OUT)
spp <- commandArgs(TRUE); if (!length(spp)) spp <- c("coyote", "white-tailed_deer", "eastern_gray_squirrel", "bobcat", "fisher")
nm <- fread(file.path(DA, "prototype_spatial_trend/fleet_union_prep/camera_name_map.csv"))
dep <- fread(file.path(V4, "combined_deployments_v4.csv"), colClasses = list(character = c("project_id", "deployment_id", "site_name")))
dep[, year := as.integer(year)]; dep[, site := paste(project_id, site_name)]
sq <- fread(cmd = paste("gzcat", shQuote(file.path(V4, "combined_sequences_v4.csv.gz"))), select = c("project_id", "deployment_id", "genus", "species", "start_time"),
            colClasses = list(character = c("project_id", "deployment_id")))
sq[, sci := paste(genus, species)]; sq[, night := as.Date(substr(start_time, 1, 10))]
out <- rbindlist(lapply(spp, function(sp) {
  inp <- readRDS(file.path(SS, "inputs_v4", paste0(sp, "_l48.rds"))); stopifnot(identical(inp$cam_file, "l48_cam_site_years_v4.csv"))
  names_sp <- unique(nm[species == sp, sciname]); stopifnot(length(names_sp) > 0)
  d <- dep[year %in% inp$years & site %in% inp$cam$site]
  dn <- unique(sq[sci %in% names_sp, .(project_id, deployment_id, night)])
  det <- unique(dn[d[, .(project_id, deployment_id, site, year)], on = .(project_id, deployment_id), nomatch = 0L][, .(site, year, night)])[, .(det_nights = .N), by = .(site, year)]
  sy <- d[, .(nights = pmin(sum(survey_nights, na.rm = TRUE), 365)), by = .(site, year)]
  sy <- merge(sy, det, by = c("site", "year"), all.x = TRUE); sy[is.na(det_nights), det_nights := 0]; sy[, det_nights := pmin(det_nights, nights)]
  data.table(species = sp, site_years = nrow(sy), m1 = mean(sy$det_nights > 0), m2 = sum(sy$det_nights) / sum(sy$nights),
             mean_nights = mean(sy$nights), names = paste(names_sp, collapse = " | "))
}))
print(out); fwrite(out, OUT)
