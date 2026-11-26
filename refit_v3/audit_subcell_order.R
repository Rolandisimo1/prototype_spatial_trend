# Audit every bundle for the sub-cell order bug. Sorted blocks hold neighbouring 5 km sub-cells, so MWMT varies
# little within a cell50 block; scrambled blocks look like random draws from the whole range.
# ratio = mean within-block SD / overall SD of MWMT_inat[, 1]. Read-only.
L <- readLines("/home/rwkays/isdm/refit_v3/bundle_list.txt")
out <- "/share/rwkays/rwkays/refit_v3/diagnostics/subcell_order_audit.csv"
if (file.exists(out)) stop("exists: ", out)
res <- lapply(L, function(f) {
  r <- tryCatch({
    b <- readRDS(f); cl <- b$constants_list
    x <- cl$MWMT_inat; if (is.null(x)) stop("no MWMT_inat"); x <- if (is.null(dim(x))) x else x[, 1]
    s <- cl$inat_cell50_start; e <- cl$inat_cell50_end
    w <- mapply(function(a, z) if (z > a) sd(x[a:z]) else NA_real_, s, e)
    data.frame(ratio = mean(w, na.rm = TRUE) / sd(x), nrow = length(x), ncell50 = length(s), err = "")
  }, error = function(e) data.frame(ratio = NA, nrow = NA, ncell50 = NA, err = conditionMessage(e)))
  cbind(file = f, mtime = format(file.mtime(f), "%F"), r)
})
d <- do.call(rbind, res)
d$verdict <- ifelse(is.na(d$ratio), "n/a", ifelse(d$ratio > 0.6, "SCRAMBLED", "sorted"))
write.csv(d, out, row.names = FALSE)
print(table(d$verdict))
