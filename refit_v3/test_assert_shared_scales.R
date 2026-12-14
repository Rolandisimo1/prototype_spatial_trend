# Unit test of assert_shared_scales() (no nimble needed): pass case + 4 failure cases.
ex <- parse("v3_covariate_functions.R")
for (e in ex) if (is.call(e) && identical(as.character(e[[2]]), "assert_shared_scales")) eval(e)
yrs <- 2021:2025; m <- mean(yrs); s <- sd(yrs)
cam_year <- sample(yrs, 50, TRUE)
X <- matrix(rnorm(100), 50, 2, dimnames = list(NULL, c("a", "b")))
XI <- array(rnorm(30), c(3, 2, 5), dimnames = list(NULL, c("a", "b"), yrs))
mk <- function() list(constants_list = list(year_occ = (cam_year - m) / s, year_vals = (yrs - m) / s,
                       occ_covars = X, xdat_inat = XI, has_SVC = TRUE),
                      scales = list(year = list(cam = c(m, s), inat = c(m, s)),
                                    a = list(cam = c(1, 2), inat = c(1, 2)), b = list(derived = TRUE, from = "a"),
                                    MWMT = list(cam = c(0, 1), inat = c(0, 1)), MCMT = list(cam = c(0, 1), inat = c(0, 1))))
expect_fail <- function(b, what) { r <- tryCatch({assert_shared_scales(b); "PASSED"}, error = function(e) conditionMessage(e))
  cat(sprintf("%-38s -> %s\n", what, if (r == "PASSED") "NOT CAUGHT (BAD)" else paste("caught:", substr(r, 1, 90)))) }
cat("pass case: "); assert_shared_scales(mk())
b <- mk(); b$scales$a$inat <- c(1, 2.5); expect_fail(b, "different iNat SD for a covariate")
b <- mk(); b$constants_list$year_occ <- as.numeric(scale(cam_year)); expect_fail(b, "year_occ z-scored over deployment rows")
b <- mk(); b$scales$MWMT <- NULL; expect_fail(b, "MWMT unregistered")
b <- mk(); dimnames(b$constants_list$xdat_inat)[[2]] <- c("b", "a"); expect_fail(b, "column order differs between streams")
