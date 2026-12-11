# t02_coverage.R -- repeated camera + iNat fits for a coverage check. Env: SP, NREP, SCENS (comma list), OUT, SEED0.
SS_DIR <- Sys.getenv("SS_DIR", "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims")
source(file.path(SS_DIR, "R/sim_core.R")); tmb_dll()
sp <- Sys.getenv("SP", "fisher"); nrep <- as.integer(Sys.getenv("NREP", "5")); rep0 <- as.integer(Sys.getenv("REP_FROM", "1")); scens <- strsplit(Sys.getenv("SCENS", "m3,m3p5,zero,p3"), ",")[[1]]
OUT <- Sys.getenv("OUT"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE); seed0 <- as.integer(Sys.getenv("SEED0", "1000"))
inp <- readRDS(file.path(SS_DIR, Sys.getenv("IN_DIR", "inputs"), paste0(sp, "_l48.rds")))   # IN_DIR / MOM_FILE: footprint scenario (2026-12-03)
mom <- fread(file.path(SS_DIR, Sys.getenv("MOM_FILE", "design/cam_moments_l48.csv")))[species == sp]; stopifnot(nrow(mom) == 1)
bp <- fread(file.path(SS_DIR, "design/inat_bpop_l48.csv"))[species == sp, b_pop]
ALL_SCEN <- c(names(SCEN_PCT), "random")
NMAX_MODE <- Sys.getenv("NMAX_MODE", "global"); stopifnot(NMAX_MODE %in% c("global", "site"))   # 2026-12-07
for (sc in scens) for (k in rep0 - 1L + seq_len(nrep)) {
  f_out <- file.path(OUT, sprintf("%s_%s_rep%03d.rds", sp, sc, k)); if (file.exists(f_out)) next
  seed <- seed0 + 1000 * match(sc, ALL_SCEN) + k; set.seed(seed)
  tr <- make_truth(inp, sc, mom); cam <- sim_camera(tr, inp$cam); ina <- sim_inat(tr, inp, b_pop = bp)
  f <- tryCatch(fit_stream_model(inp, list(cam = cam, inat = ina), Nmax = if (NMAX_MODE == "site") tr$Nmax_site else tr$Nmax, hyper_int = Sys.getenv("HYPER", "0") == "1",
    sig_u_prior = as.integer(Sys.getenv("SIGP", "0")), reml = Sys.getenv("REML", "0") == "1"), error = function(e) e)
  if (inherits(f, "error")) { saveRDS(list(error = conditionMessage(f), seed = seed), f_out); next }
  sm <- if (f$ok_pd) summarise_draws(f, inp, tr) else NULL
  saveRDS(list(sp = sp, scen = sc, rep = k, seed = seed, conv = f$conv, pdHess = f$pdHess, ok_pd = f$ok_pd, t = c(f$t_opt, f$t_sd), t_all = f$t_all, hyper = f$hyper, nmax_mode = NMAX_MODE, Nmax = tr$Nmax, Nmax_site_sum = sum(tr$Nmax_site),
               truth = list(pct = tr$pct, mu = tr$mu, b0 = tr$b0, r = tr$r), fixed = f$fixed, sm = sm), f_out)
  cat(sc, k, "done", round(f$t_opt + f$t_sd), "s\n")
}
