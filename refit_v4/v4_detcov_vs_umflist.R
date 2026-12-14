#!/usr/bin/env Rscript
# v4_detcov_vs_umflist.R -- correlation of the new v4 detection covariates with the old standardised values in umflist
# (Roland 2026-12-03). Fleet deployments matched on project_id + deployment_id + coordinates (5 dp). umflist obsCovs:
# canopy_height_scaled; log_roaddist_scaled (LINEAR km distance, the field the models used -- 01_Prep_UMFs.R name swap);
# roaddist_scaled (the log). Usage: Rscript v4_detcov_vs_umflist.R <std csv> <umflist RDS> <out csv>
suppressMessages({ library(data.table); library(unmarked) })
a <- commandArgs(TRUE); if (file.exists(a[3])) stop("exists: ", a[3])
v <- fread(a[1], colClasses = list(character = c("project_id", "deployment_id")))
u <- readRDS(a[2])[[1]]; s <- as.data.table(siteCovs(u)); oc <- obsCovs(u); J <- ncol(getY(u))
first <- function(x) matrix(x, ncol = J, byrow = TRUE)[, 1]
s[, `:=`(old_canopy = first(oc$canopy_height_scaled), old_logroad_field = first(oc$log_roaddist_scaled), old_roaddist_field = first(oc$roaddist_scaled))]
kk <- function(x) paste(x$project_id, x$deployment_id, sprintf("%.5f", x$latitude), sprintf("%.5f", x$longitude))
v[, key := kk(v)]; s[, key := kk(s)]; v <- unique(v, by = "key")
m <- merge(s, v[, .(key, canopy_height_scaled, log_roaddist_scaled, canopy_imputed)], by = "key")
cat("umflist deployments:", nrow(s), "; matched to v4:", nrow(m), "\n")
cc <- function(x, y) { ok <- is.finite(x) & is.finite(y); c(n = sum(ok), pearson = cor(x[ok], y[ok]), spearman = cor(x[ok], y[ok], method = "spearman")) }
r <- rbind(canopy_vs_old_canopy = cc(m$canopy_height_scaled, m$old_canopy),
           logroad_vs_old_field_used_linear = cc(m$log_roaddist_scaled, m$old_logroad_field),
           logroad_vs_old_log_field = cc(m$log_roaddist_scaled, m$old_roaddist_field))
print(round(r, 3)); fwrite(data.table(comparison = rownames(r), r), a[3])
