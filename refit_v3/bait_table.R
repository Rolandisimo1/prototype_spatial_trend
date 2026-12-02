#!/usr/bin/env Rscript
# =============================================================================
# bait_table.R -- bait status of every camera deployment in combined_deployments_all.csv (Roland 2026-12-02).
# Source: dog_global_CT/cleaning_outputs/wi_deployments_cleaned.csv.gz, bait_type (blank, None, Scent, Meat, Other,
#   Visual, Acoustic). Baited = Scent, Meat, Other, Visual or Acoustic; blank/None = unbaited.
# Join: (1) project_id + deployment_name (the raw table's "CA_"/"NS_" prefixes stripped from numeric project ids);
#       (2) where that fails, coordinates rounded to 3 decimals + year (WI year = deployment_window_start).
#   Several WI rows on one key: baited if any is baited.
# Snapshot USA (WI projects named "Snapshot USA ...", and the pre-WI "Snapshot USA 20xx" ids) is unbaited by protocol --
#   WI itself codes every Snapshot deployment None. Without this rule the coordinate fallback marks 5 Snapshot cameras of
#   2023-2025 as baited because another project's baited camera sat at the same coordinates that year.
# Deployments outside WI: unbaited.
# Usage: Rscript bait_table.R <wi_deployments_cleaned.csv.gz> <combined_deployments_all.csv> <out csv (must not exist)>
# =============================================================================
suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE); if (file.exists(a[3])) stop("exists: ", a[3])
w <- fread(cmd = paste("gzcat", shQuote(a[1])), select = c("project_id", "project_name", "deployment_name", "latitude", "longitude",
           "deployment_window_start", "bait_type"), colClasses = list(character = "deployment_window_start"))
BAITED <- c("Scent", "Meat", "Other", "Visual", "Acoustic")
w[, bait := fifelse(bait_type %in% BAITED, bait_type, "unbaited")]; w[, yr := as.integer(substr(deployment_window_start, 1, 4))]
snap <- unique(w[grepl("^Snapshot USA", project_name), project_id])
d <- fread(a[2]); d[, pid := sub("^[A-Z]{2}_", "", project_id)]
d[, k1 := paste(pid, deployment_id)]; w[, k1 := paste(project_id, deployment_name)]
pick <- function(b) if (any(b != "unbaited")) b[b != "unbaited"][1] else "unbaited"
d <- merge(d, w[, .(bait1 = pick(bait)), by = k1], by = "k1", all.x = TRUE)
w[, k2 := paste(round(longitude, 3), round(latitude, 3), yr)]; d[, k2 := paste(round(longitude, 3), round(latitude, 3), year)]
d <- merge(d, w[, .(bait2 = pick(bait)), by = k2], by = "k2", all.x = TRUE)
d[, how := fifelse(grepl("Snapshot", project_id) | pid %in% as.character(snap), "Snapshot USA (protocol)",
             fifelse(!is.na(bait1), "project+name", fifelse(!is.na(bait2), "coords3+year", "not in WI")))]
d[, bait := fifelse(how == "project+name", bait1, fifelse(how == "coords3+year", bait2, "unbaited"))]
d[, bait_if_no_snapshot_rule := fifelse(!is.na(bait1), bait1, fifelse(!is.na(bait2), bait2, "unbaited"))]
print(d[, .N, by = .(window = year >= 2021 & year <= 2025, how)][order(-window, how)])
print(d[bait != "unbaited" | bait_if_no_snapshot_rule != "unbaited", .(project_id, year, how, bait, bait_if_no_snapshot_rule)])
fwrite(d[, .(project_id, subproject_name, deployment_id, year, longitude, latitude, how, bait, bait_if_no_snapshot_rule)], a[3])
