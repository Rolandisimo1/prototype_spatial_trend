#!/usr/bin/env Rscript
# deer_tail_cell_check.R -- for the cell(s) holding the deer abundance tail: camera site-years, detecting share,
# per-window detection share, CAR neighbours of the cell, and how extreme its MCMT / MWMT values are among camera sites.
# Usage: RUN_ROOT=... Rscript deer_tail_cell_check.R <run> <cell> [<cell> ...]
a <- commandArgs(TRUE); run <- a[1]; cells <- as.integer(a[-1])
RD <- file.path(Sys.getenv("RUN_ROOT", "/share/rwkays/rwkays/refit_v3/HPC_r2"), run)
b <- readRDS(file.path(RD, paste0("input_data_", run, ".RDS"))); cl <- b$constants_list
y <- b$real_data$y; if (is.null(y)) y <- b$data_list$y
cat("names constants:", paste(names(cl), collapse = " "), "\n")
cat("names data:", paste(names(b$data_list), collapse = " "), "| real_data:", paste(names(b$real_data), collapse = " "), "\n")
for (cc in cells) {
  k <- which(cl$cell == cc); yy <- y[k, , drop = FALSE]
  cat("\ncell", cc, ": site-years", length(k), "; detecting", sum(rowSums(yy, na.rm = TRUE) > 0),
      "; windows", sum(!is.na(yy)), "with detection", sum(yy, na.rm = TRUE), sprintf("(%.3f)", mean(yy, na.rm = TRUE)), "\n")
  print(table(year = b$real_data$occ.covs$year[k], detecting = rowSums(yy, na.rm = TRUE) > 0))
  if (!is.null(cl$num)) { st <- c(0, cumsum(cl$num)); nb <- if (cl$num[cc] > 0) cl$adj[(st[cc] + 1):st[cc + 1]] else integer(0)
    cat("CAR neighbours of cell", cc, ":", cl$num[cc], "->", paste(nb, collapse = ","), "\n")
    cat("camera site-years in neighbour cells:", sum(cl$cell %in% nb), "\n") }
  cat("MCMT (SD units) of cell:", unique(round(cl$MCMT[k], 3)), "; camera sites with MCMT >= that:", sum(cl$MCMT >= min(cl$MCMT[k]) - 1e-9),
      "of", length(cl$MCMT), "; max elsewhere", round(max(cl$MCMT[cl$cell != cc]), 3), "\n")
  cat("MWMT (SD units) of cell:", unique(round(cl$MWMT[k], 3)), "\n")
}
cat("\nall-cells detection share per window:", round(mean(y, na.rm = TRUE), 3), "; detecting share of site-years:",
    round(mean(rowSums(y, na.rm = TRUE) > 0), 3), "\n")
