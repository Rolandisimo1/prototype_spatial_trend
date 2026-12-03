#!/usr/bin/env Rscript
# cam_moments_split_v4.R -- why m1 (share of site-years with a detection) fell from old to v4 for deer and eastern gray
# squirrel (Roland 2026-12-03). Site-years are inside each species' range in BOTH versions (sites from inputs*/<sp>_l48.rds,
# whose camera table is cut to the species' union range cells). Splits v4 site-years by source (current fleet vs new
# public WI), by range position (edge = an in-range cell with fewer than 8 in-range queen neighbours, incl. coast; else
# interior) and, for detections, by the event basis of the sequences. Binomial 95% intervals (Wilson).
suppressPackageStartupMessages(library(data.table))
DA <- "/Users/rwkays/claude_code/data_integration_arielle"; SS <- file.path(DA, "stream_sims_wt/stream_sims"); V4 <- file.path(DA, "raw_cam_data_v4")
nm <- fread(file.path(DA, "prototype_spatial_trend/fleet_union_prep/camera_name_map.csv"))
wil <- function(k, n) { p <- k / n; z <- 1.96; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); sprintf("%.3f [%.3f, %.3f]", p, c0 - h, c0 + h) }
dep <- fread(file.path(V4, "combined_deployments_v4.csv"), colClasses = list(character = c("project_id", "deployment_id", "site_name")))
dep[, year := as.integer(year)]; dep[, site := paste(project_id, site_name)]
sq <- fread(cmd = paste("gzcat", shQuote(file.path(V4, "combined_sequences_v4.csv.gz"))), select = c("project_id", "deployment_id", "genus", "species", "start_time", "event_basis"),
            colClasses = list(character = c("project_id", "deployment_id")))
sq[, sci := paste(genus, species)]
out <- list()
for (sp in commandArgs(TRUE)) {
  inp <- readRDS(file.path(SS, "inputs_v4", paste0(sp, "_l48.rds")))
  edge <- inp$cells$cell50[lengths(inp$adj) < 8]
  d <- dep[year %in% inp$years & site %in% inp$cam$site]
  d <- merge(d, unique(inp$cam[, .(site, year, cell50)]), by = c("site", "year"))
  nms <- unique(nm[species == sp, sciname])
  hit <- unique(sq[sci %in% nms, .(project_id, deployment_id, event_basis)])
  d[, det := paste(project_id, deployment_id) %in% paste(hit$project_id, hit$deployment_id)]
  sy <- d[, .(det = any(det), src = if (all(source == "current fleet")) "current fleet" else if (all(source != "current fleet")) "new public WI" else "mixed",
              pos = if (cell50[1] %in% edge) "edge" else "interior"), by = .(site, year)]
  out[[sp]] <- rbind(sy[, .(species = sp, group = "v4 all", site_years = .N, m1 = wil(sum(det), .N))],
                     sy[, .(species = sp, site_years = .N, m1 = wil(sum(det), .N)), by = .(group = paste("v4", src))],
                     sy[, .(species = sp, site_years = .N, m1 = wil(sum(det), .N)), by = .(group = paste("v4", pos))],
                     sy[, .(species = sp, site_years = .N, m1 = wil(sum(det), .N)), by = .(group = paste("v4", src, pos))], fill = TRUE)
  eb <- sq[sci %in% nms & paste(project_id, deployment_id) %in% paste(d$project_id, d$deployment_id), .N, by = event_basis]
  cat(sp, "sequences of the species on these deployments by event_basis:", paste(eb$event_basis, eb$N, collapse = "; "), "\n")
  # all-mammal detection on the same site-years: do the new WI sites record mammals at all as often?
  anym <- unique(sq[paste(project_id, deployment_id) %in% paste(d$project_id, d$deployment_id), .(project_id, deployment_id)])
  d[, any_seq := paste(project_id, deployment_id) %in% paste(anym$project_id, anym$deployment_id)]
  cat(sp, "share of site-years with ANY sequence, by source:\n"); print(d[, .(any = any(any_seq)), by = .(site, year, source)][, .(share_any_sequence = round(mean(any), 3), .N), by = source])
}
R <- rbindlist(out); print(R)
fwrite(R, file.path(SS, "design/cam_moments_split_v4.csv"))
