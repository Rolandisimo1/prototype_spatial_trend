#!/usr/bin/env Rscript
# v4_canopy_diag.R -- why GLAD 2019 canopy (v4) correlates 0.89, not ~1, with umflist canopy_height_scaled.
# Back-transforms the old z-scores to metres with the mean/SD implied by the robust (median) fit on matched rows,
# then tabulates disagreements. Usage: Rscript v4_canopy_diag.R <std_v2 csv> <umflist RDS> <out csv>
suppressMessages({ library(data.table); library(unmarked) })
a <- commandArgs(TRUE); if (file.exists(a[3])) stop("exists: ", a[3])
v <- fread(a[1], colClasses = list(character = c("project_id", "deployment_id")))
u <- readRDS(a[2])[[1]]; s <- as.data.table(siteCovs(u)); J <- ncol(getY(u))
s[, old_z := matrix(obsCovs(u)$canopy_height_scaled, ncol = J, byrow = TRUE)[, 1]]
kk <- function(x) paste(x$project_id, x$deployment_id, sprintf("%.5f", x$latitude), sprintf("%.5f", x$longitude))
v[, key := kk(v)]; s[, key := kk(s)]; v <- unique(v, by = "key")
m <- merge(s, v[, .(key, glad = canopy_m)], by = "key")
# exact agreement test: if old = (glad - mu)/sd for most rows, the mode of the implied (mu, sd) is shared
f <- lm(old_z ~ glad, data = m[glad <= 100]); mu <- -coef(f)[1] / coef(f)[2]; sdv <- 1 / coef(f)[2]
m[, old_m := old_z * sdv + mu]; m[, d := old_m - glad]
cat(sprintf("implied old mean %.3f sd %.3f ; rows %d\n", mu, sdv, nrow(m)))
cat("glad > 100 (water/snow/no-data codes):", m[glad > 100, .N], "; old implied > 100:", m[old_m > 100, .N], "\n")
cat("|old - glad| <= 0.5 m:", m[abs(d) <= 0.5, .N], "; 0.5-5 m:", m[abs(d) > 0.5 & abs(d) <= 5, .N], "; > 5 m:", m[abs(d) > 5, .N], "\n")
cat("pearson all", round(cor(m$old_z, m$glad), 3), "; excluding old implied > 100:", round(m[old_m <= 100, cor(old_z, glad)], 3),
    "; within 0.5 m share", round(m[, mean(abs(d) <= 0.5)], 3), "\n")
print(quantile(m$d, c(0, .01, .05, .25, .5, .75, .95, .99, 1)))
print(m[abs(d) > 5][order(-abs(d))][1:15, .(project_id, deployment_id, year, latitude, longitude, glad, old_m = round(old_m, 1))])
m[, big := abs(d) > 5]; print(m[, .(n = .N, big = sum(big), share = round(mean(big), 3)), by = year][order(year)])
fwrite(m[abs(d) > 5, .(project_id, deployment_id, year, latitude, longitude, glad, old_m)], a[3])
