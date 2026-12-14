# =============================================================================
# sim_core.R -- truth, observation and fitting functions for stream_sims (Tier A/B/C project).
# Source this file; it defines functions only.
#
# Truth (SIM_LOG 2026-11-28; Roland's rulings Q4):
#   log lambda[i,t] = b0 + X[i,] beta + s[i] + theta[i] * tau[t] + eps[i,t],  tau = year - 5.5 (t = 1..10)
#   s      : proper CAR (rho 0.99) on the queen adjacency, rescaled to SD SPATIAL_SD (1.0)
#   theta  : mu + u, u = proper CAR (rho 0.99) rescaled to SD log(1.02) and centred (cells diverge around the mean)
#   eps    : iid N(0, 0.1)
#   mu     : log(1 + pct/100); scenario "random" draws pct ~ U(-10, 10), the fixed scenarios use -3, -3.5, 0, +3
#   beta   : v3 camera GLM coefficients (bobcat file) for the species, on the pooled z-scores in inputs$cells
#   b0, r  : solved so the real fleet camera moments (design/cam_moments_l48.csv) are matched exactly at the
#            species' camera layout (closed forms of the RN model, below)
# Observation (Sim 1, unbiased):
#   camera  N ~ Pois(lambda), detection nights ~ Bin(K, 1 - (1 - r)^N)
#   iNat    Pois(lambda * E * pop * exp(alpha)), pop = exp(log_pop) (log1p people per km2, 50 km mean);
#           alpha calibrated so expected records equal the species' real records over the 10 years
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix) })

SPATIAL_SD <- 1.0; TREND_SD <- log(1.02); EPS_SD <- 0.1; CAR_RHO <- 0.99
SCEN_PCT <- c(m3 = -3, m3p5 = -3.5, zero = 0, p3 = 3)

#' adjacency list -> sparse W, and the near-ICAR structure used by the TMB model
adj_W <- function(adj) {
  I <- length(adj); ii <- rep(seq_len(I), lengths(adj))
  sparseMatrix(i = ii, j = unlist(adj), x = 1, dims = c(I, I))
}
nicar_Q <- function(adj, delta = 0.01) {
  W <- adj_W(adj); d <- rowSums(W)
  Q <- Diagonal(x = ifelse(d > 0, d + delta, 1)) - W
  as(as(Q, "generalMatrix"), "TsparseMatrix")
}
#' draw from a proper CAR, rescaled to empirical SD `sd` (and centred if centre = TRUE)
car_draw <- function(adj, sd, rho = CAR_RHO, centre = TRUE) {
  W <- adj_W(adj); d <- rowSums(W)
  Q <- Diagonal(x = ifelse(d > 0, d, 1)) - rho * W
  L <- Cholesky(as(Q, "symmetricMatrix"), perm = TRUE, LDL = FALSE)
  z <- rnorm(nrow(Q))
  x <- as.numeric(solve(L, solve(L, z, system = "Lt"), system = "Pt"))
  # 2026-12-02 FIX: on a range graph with several connected components, each component's level is constrained only by
  # (1 - rho) and got a huge free offset (eastern gray squirrel: values to 12-18 SD in 2- to 30-cell pieces; fisher: 28% of
  # the field variance between its 5 components). Centre and rescale WITHIN each component; an isolated cell gets an
  # independent N(0, sd). A single-component graph (coyote, deer, bobcat) gives exactly the old field.
  cp <- graph_components(adj)
  if (max(cp) == 1L) { if (centre) x <- x - mean(x); return(x / sd(x) * sd) }
  for (k in seq_len(max(cp))) { j <- which(cp == k)
    if (length(j) == 1L) { x[j] <- rnorm(1, 0, sd); next }
    v <- x[j]; if (centre) v <- v - mean(v); x[j] <- v / sd(v) * sd }
  x
}
graph_components <- function(adj) {
  n <- length(adj); comp <- rep(NA_integer_, n); k <- 0L
  for (s in seq_len(n)) if (is.na(comp[s])) { k <- k + 1L; q <- s; comp[s] <- k
    while (length(q)) { v <- q[1]; q <- q[-1]; nb <- adj[[v]][is.na(comp[adj[[v]]])]; comp[nb] <- k; q <- c(q, nb) } }
  comp
}

#' design matrix of the 15 v3 GLM terms (12 main effects, log_pop_sq, two interactions), shared by truth and fit
GLM_MAIN <- c("log_pop", "ag", "deciduous", "evergreen", "mixed", "rugged", "MWMT", "MCMT", "CWD", "log_dist_water", "wetland", "pa_strict")
design_X <- function(cells) {
  z <- function(v) cells[[paste0("z_", v)]]; zp <- z("log_pop")
  X <- sapply(GLM_MAIN, z)
  cbind(X, log_pop_sq = (zp - mean(zp))^2, `log_dist_water:CWD` = z("log_dist_water") * z("CWD"),
        `forest_total:MWMT` = z("forest_total") * z("MWMT"))
}
GLM_TERMS <- c(GLM_MAIN, "log_pop_sq", "log_dist_water:CWD", "forest_total:MWMT")
glm_beta <- function(glm) { cf <- setNames(glm$coef, glm$term); stopifnot(all(GLM_TERMS %in% names(cf))); cf[GLM_TERMS] }
glm_eta <- function(cells, glm) as.numeric(design_X(cells) %*% glm_beta(glm))

#' solve b0 and r so the RN model reproduces m1 (share of site-years detecting) and m2 (detection nights per night)
#' eta_s: covariate + spatial part at each camera site-year (without b0); K_s: nights
calib_rn <- function(eta_s, K_s, m1, m2) {
  # Solve b0, r so the simulated camera moments equal the real ones; NULL when no solution with r >= 0.002 exists.
  # 2026-11-30: for ~0.4% of fisher field draws there is none (fisher m3 rep 56: the field clusters detections more than
  # the real data; even r -> 0 misses detection nights per night by 12%). make_truth then redraws the fields.
  f <- function(p) {
    lam <- exp(p[1] + eta_s); r <- plogis(p[2])
    c(mean(1 - exp(-lam * (1 - (1 - r)^K_s))) - m1, sum(K_s * (1 - exp(-lam * r))) / sum(K_s) - m2)
  }
  g <- function(p) sum((f(p) / c(m1, m2))^2)
  o <- optim(c(0, qlogis(0.05)), g, method = "Nelder-Mead", control = list(reltol = 1e-14, maxit = 5000))
  o <- optim(o$par, g, method = "BFGS", control = list(reltol = 1e-16))
  if (max(abs(f(o$par) / c(m1, m2))) > 1e-4 || plogis(o$par[2]) < 0.002) return(NULL)
  list(b0 = o$par[1], r = plogis(o$par[2]))
}

#' one truth replicate. scen: "random" or a name of SCEN_PCT. cam: the camera site-year table to calibrate on.
make_truth <- function(inp, scen, mom, cam = inp$cam) {
  I <- nrow(inp$cells); T <- length(inp$years); tau <- seq_len(T) - (T + 1) / 2
  pct <- if (scen == "random") runif(1, -10, 10) else SCEN_PCT[[scen]]
  mu <- log(1 + pct / 100)
  eta_x <- glm_eta(inp$cells, inp$glm)
  # fields are redrawn (up to 20 times) until the RN truth can reproduce the real camera moments (see calib_rn)
  for (attempt in 1:20) {
    s <- car_draw(inp$adj, SPATIAL_SD, centre = TRUE)
    u <- car_draw(inp$adj, TREND_SD, centre = TRUE)
    theta <- mu + u
    eps <- matrix(rnorm(I * T, 0, EPS_SD), I, T)
    base <- eta_x + s
    eta_cam <- base[cam$i] + theta[cam$i] * tau[cam$t] + eps[cbind(cam$i, cam$t)]
    cb <- calib_rn(eta_cam, cam$nights, mom$m1, mom$m2)
    if (!is.null(cb)) break
  }
  if (is.null(cb)) stop("no calibratable field in 20 draws")
  loglam <- cb$b0 + base + outer(theta, tau) + eps
  # RN truncation for the fit: covers the largest camera-site abundance with P(N > Nmax) < 1e-8
  Nmax <- as.integer(max(10, qpois(1 - 1e-8, max(exp(loglam[cbind(cam$i, cam$t)])))))
  # per-site-year bound (2026-12-07, NMAX_MODE=site): same 1e-8 tail rule at TWICE each site-year's true abundance,
  # so a fit that overshoots the truth twofold is still covered; never above the global Nmax. The global rule summed
  # every site-year to the network maximum (coyote v4: up to 2,246 x 44,841 terms, > 1 TB of AD tape).
  Nmax_site <- pmin(Nmax, as.integer(pmax(10, qpois(1 - 1e-8, 2 * exp(loglam[cbind(cam$i, cam$t)])))))
  list(scen = scen, pct = pct, mu = mu, b0 = cb$b0, r = cb$r, attempts = attempt, Nmax = Nmax, Nmax_site = Nmax_site, eta_x = eta_x, s = s, theta = theta, eps = eps,
       tau = tau, loglam = loglam)
}

sim_camera <- function(tr, cam) {
  lam <- exp(tr$loglam[cbind(cam$i, cam$t)])
  N <- rpois(length(lam), lam)
  y <- rbinom(length(lam), cam$nights, 1 - (1 - tr$r)^N)
  data.table(i = cam$i, t = cam$t, K = cam$nights, y = y, N = N)
}
sim_inat <- function(tr, inp, b_pop = 1) {
  # literal "lambda x human population": multiplier (1 + people/km2)^b_pop = exp(b_pop * log_pop), b_pop = 1
  E <- inp$inat_E; keep <- which(E > 0, arr.ind = TRUE)
  rel <- exp(tr$loglam[keep] + log(E[keep]) + b_pop * inp$cells$log_pop[keep[, 1]])
  alpha <- log(sum(inp$inat_obs) / sum(rel))
  data.table(i = keep[, 1], t = keep[, 2], logE = log(E[keep]), y = rpois(length(rel), rel * exp(alpha)), alpha_true = alpha)
}

## ---------------------------------------------------------------------------- fitting
tmb_dll <- function(dir = file.path(SS_DIR, "tmb")) {
  cpp <- file.path(dir, "stream_model.cpp"); lib <- TMB::dynlib(file.path(dir, "stream_model"))   # adds the extension
  if (!file.exists(lib) || file.mtime(cpp) > file.mtime(lib)) TMB::compile(cpp, flags = "-O2", framework = "TMBad")
  dyn.load(lib); invisible("stream_model")
}

#' fit the integrated model. obs: list(cam=, inat=, ac=, hv=, ed=) (NULL = stream off).
#' Returns draws-based summaries of theta (cell trend), Tier B, Tier C and the national abundance-weighted trend.
HYPER_K <- 7L
fit_stream_model <- function(inp, obs, n_draw = 1000, Nmax = NULL, silent = TRUE, fix_log_sigma_u = NULL, hyper_int = FALSE,
                             sig_u_prior = 0L, sig_u_scale = 0.05, reml = FALSE) {
  I <- nrow(inp$cells); T <- length(inp$years); tau <- seq_len(T) - (T + 1) / 2
  X <- design_X(inp$cells)
  e0 <- integer(0); n0 <- numeric(0)
  A0 <- as(sparseMatrix(i = 1, j = 1, x = 0, dims = c(1, I)), "TsparseMatrix")
  cam <- obs$cam; ina <- obs$inat
  if (is.null(Nmax)) stop("Nmax (RN truncation) must be given")
  # Nmax: one integer (global bound, the original rule) or one per camera row (per-site-year bound)
  cam_Nmax <- integer(0)
  if (length(Nmax) > 1) { stopifnot(!is.null(cam), length(Nmax) == nrow(cam), all(Nmax >= 1)); cam_Nmax <- as.integer(Nmax); Nmax <- max(cam_Nmax) }
  dat <- list(I = I, T = T, tau_t = tau, X = X, Q = nicar_Q(inp$adj),
              use_cam = as.integer(!is.null(cam)), use_inat = as.integer(!is.null(ina)), use_ac = 0L, use_hv = 0L, use_ed = 0L,
              cam_i = if (is.null(cam)) e0 else cam$i - 1L, cam_t = if (is.null(cam)) e0 else cam$t - 1L,
              cam_K = if (is.null(cam)) n0 else as.numeric(cam$K), cam_y = if (is.null(cam)) n0 else as.numeric(cam$y), Nmax = as.integer(Nmax), cam_Nmax = cam_Nmax,
              in_i = if (is.null(ina)) e0 else ina$i - 1L, in_t = if (is.null(ina)) e0 else ina$t - 1L,
              in_y = if (is.null(ina)) n0 else as.numeric(ina$y), in_logE = if (is.null(ina)) n0 else ina$logE,
              logpop = inp$cells$z_log_pop,
              ac_i = e0, ac_t = e0, ac_K = n0, ac_y = n0,
              hv_c = e0, hv_t = e0, hv_y = n0, hv_logoff = n0, A = A0,
              ed_i = e0, ed_t = e0, ed_y = n0, sig_u_prior = as.integer(sig_u_prior), sig_u_scale = sig_u_scale)
  par <- list(b0 = 0, beta = rep(0, ncol(X)), mu = 0, log_sigma_s = 0, log_sigma_u = log(0.02), log_sigma_eps = log(0.1),
              s = rep(0, I), theta = rep(0, I), eps = matrix(0, I, T), logit_r = qlogis(0.02),
              alpha = 0, b_pop = 0, gamma_free = rep(0, T - 1), log_c = 0, log_q = 0, log_qe = 0, logit_fp = qlogis(0.02))
  off <- c("log_c", "log_q", "log_qe", "logit_fp")
  if (is.null(cam)) off <- c(off, "logit_r")
  if (is.null(ina)) off <- c(off, "alpha", "b_pop", "gamma_free")
  if (!is.null(fix_log_sigma_u)) { par$log_sigma_u <- fix_log_sigma_u; off <- c(off, "log_sigma_u") }   # diagnostic only
  map <- lapply(par[off], function(p) factor(rep(NA, length(p)))); names(map) <- off
  # REML (2026-11-30): the regression-type fixed effects are integrated out with the fields (flat priors, Laplace = exact
  # for the Gaussian parts); only the SDs and the camera detection rate stay as optimised parameters.
  rnd <- c("s", "theta", "eps", if (reml) setdiff(c("b0", "beta", "mu", "alpha", "b_pop", "gamma_free"), off))
  t0 <- Sys.time()
  obj <- TMB::MakeADFun(dat, par, random = rnd, map = map, DLL = "stream_model", silent = silent)
  opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(eval.max = 2000, iter.max = 1000))
  t_opt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  sdr <- TMB::sdreport(obj, getJointPrecision = TRUE)
  t_sd <- as.numeric(difftime(Sys.time(), t0, units = "secs")) - t_opt
  fixed <- summary(sdr, "fixed")
  hyper <- NULL
  if (hyper_int && is.null(fix_log_sigma_u)) {
    ## 2026-11-28: integrate over the trend-field scale (INLA-style 1-D grid). The plug-in mode of log_sigma_u is biased
    ## low when the data barely resolve the field (bobcat: 0.0215 vs a true 0.039), which made cell intervals too narrow;
    ## with the scale fixed at its true value coverage was nominal (tests/t03_oracle_sigma.R). Refit at 7 grid values,
    ## weight each by its Laplace marginal (likelihood x priors, as coded in the template), mix the draws.
    m <- fixed["log_sigma_u", 1]; h <- max(fixed["log_sigma_u", 2], 0.25); z <- seq(-2, 3, length.out = HYPER_K)
    pts <- m + z * h; nll <- numeric(length(pts)); pars <- vector("list", length(pts)); tb <- to <- ts <- cv <- rep(NA_real_, length(pts))
    mk <- function(k) { pk <- par; mp <- map; pk$log_sigma_u <- pts[k]; mp$log_sigma_u <- factor(NA)
      # cold start: a warm start from the main mode made refits ~50x slower (19 min vs 16 s, fisher, 2026-11-29)
      TMB::MakeADFun(dat, pk, random = c("s", "theta", "eps"), map = mp, DLL = "stream_model", silent = silent) }
    for (k in seq_along(pts)) {        # keep only the optimum per grid point, so one AD tape is in memory at a time
      tk <- Sys.time(); ok <- mk(k); tb[k] <- as.numeric(difftime(Sys.time(), tk, units = "secs"))
      # capped: a normal refit takes ~110 iterations / 150 evaluations; at the low end of the grid the optimiser can
      # wander for 20x longer (fisher 352 s vs 16 s). A capped nll is an upper bound, so that point is slightly under-weighted.
      ot <- nlminb(ok$par, ok$fn, ok$gr, control = list(eval.max = 300, iter.max = 200)); cv[k] <- ot$convergence
      to[k] <- as.numeric(difftime(Sys.time(), tk, units = "secs")) - tb[k]
      nll[k] <- ot$objective; pars[[k]] <- ot$par; rm(ok); gc(FALSE)
    }
    w <- exp(-(nll - min(nll))); w <- w / sum(w)
    nd <- as.integer(round(w * n_draw)); keep <- which(nd > 0)
    hyper <- data.table(log_sigma_u = pts, nll = nll, weight = w, n_draws = nd)
    parts <- lapply(keep, function(k) { tk <- Sys.time(); ok <- mk(k); ok$fn(pars[[k]]); sk <- TMB::sdreport(ok, par.fixed = pars[[k]], getJointPrecision = TRUE)
      d <- draw_joint(ok, sk, nd[k], X); rm(ok, sk); gc(FALSE); ts[k] <<- as.numeric(difftime(Sys.time(), tk, units = "secs")); d })
    hyper[, `:=`(t_build = tb, t_opt = to, t_sd = ts, conv = cv)]
    ok_pd <- all(vapply(parts, function(p) !is.null(p), TRUE))
    draws <- if (ok_pd) list(theta = do.call(cbind, lapply(parts, `[[`, "theta")), logw = do.call(cbind, lapply(parts, `[[`, "logw"))) else NULL
  } else {
    draws <- draw_joint(obj, sdr, n_draw, X); ok_pd <- !is.null(draws)
  }
  t_all <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  list(opt = opt, sdr = sdr, conv = opt$convergence, pdHess = sdr$pdHess, ok_pd = ok_pd, draws = draws,
       t_opt = t_opt, t_sd = t_sd, t_all = t_all, Nmax = Nmax, n_cam = nrow(cam), n_inat = nrow(ina), fixed = fixed, hyper = hyper)
}

#' draws from the Laplace joint Gaussian (fixed + random) of one fitted object
#' 2026-11-28 FIX: the joint precision's row names repeat (one "theta" per cell), so indexing the mode by NAME returned
#' the first cell's value for every cell. Use the full best vector by POSITION, asserting the order.
draw_joint <- function(obj, sdr, n, X) {
  Qj <- sdr$jointPrecision; mj <- obj$env$last.par.best
  stopifnot(length(mj) == nrow(Qj), identical(unname(names(mj)), unname(rownames(Qj))))
  L <- tryCatch(Cholesky(forceSymmetric(Qj), perm = TRUE, LDL = FALSE), error = function(e) NULL)
  if (is.null(L)) return(NULL)
  Z <- matrix(rnorm(nrow(Qj) * n), nrow(Qj), n)
  D <- as.matrix(solve(L, solve(L, Z, system = "Lt"), system = "Pt")) + mj
  nm <- rownames(Qj)
  list(theta = D[nm == "theta", , drop = FALSE],
       logw = D[nm == "b0", ] + X %*% D[nm == "beta", , drop = FALSE] + D[nm == "s", , drop = FALSE])   # log mean abundance
}

#' summarise draws: cell (Tier A), Tier B (cell100), Tier C (l2code), national; abundance-weighted means of theta
summarise_draws <- function(fit, inp, tr) {
  th <- fit$draws$theta; w <- exp(fit$draws$logw - matrixStats_colmax(fit$draws$logw))
  ug <- function(g) {
    lv <- sort(unique(g)); G <- sparseMatrix(i = match(g, lv), j = seq_along(g), x = 1)
    num <- as.matrix(G %*% (w * th)); den <- as.matrix(G %*% w); est <- num / den
    wt_true <- exp(tr$eta_x + tr$s); true <- as.numeric(G %*% (wt_true * tr$theta)) / as.numeric(G %*% wt_true)
    data.table(unit = lv, true = true, mean = rowMeans(est), sd = apply(est, 1, sd),
               q05 = apply(est, 1, quantile, 0.05), q95 = apply(est, 1, quantile, 0.95),
               q025 = apply(est, 1, quantile, 0.025), q975 = apply(est, 1, quantile, 0.975),
               n_cells = as.numeric(rowSums(G)))
  }
  list(A = ug(inp$cells$cell50), B = ug(inp$cells$cell100), C = ug(inp$cells$l2code), N = ug(rep(1L, nrow(inp$cells))))
}
matrixStats_colmax <- function(m) matrix(apply(m, 2, max), nrow(m), ncol(m), byrow = TRUE)
