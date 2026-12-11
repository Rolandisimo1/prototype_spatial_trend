# t01_one_fit.R -- one local camera + iNat fit (bobcat, -3%/yr) to check the template, recovery and time.
SS_DIR <- Sys.getenv("SS_DIR", "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims")
source(file.path(SS_DIR, "R/sim_core.R")); tmb_dll()
sp <- Sys.getenv("SP", "bobcat"); scen <- Sys.getenv("SCEN", "m3")
inp <- readRDS(file.path(SS_DIR, "inputs", paste0(sp, "_l48.rds")))
mom <- fread(file.path(SS_DIR, "design/cam_moments_l48.csv"))[species == sp]
set.seed(as.integer(Sys.getenv("SEED", "1")))
tr <- make_truth(inp, scen, mom)
bp <- fread(file.path(SS_DIR, "design/inat_bpop_l48.csv"))[species == sp, b_pop]
cam <- sim_camera(tr, inp$cam); ina <- sim_inat(tr, inp, b_pop = bp)
cat(sprintf("%s %s: true mean %.2f%%/yr, b0 %.3f r %.4f Nmax %d | cam site-years %d, m1 %.3f m2 %.4f (target %.3f %.4f) | iNat records %d\n",
            sp, scen, tr$pct, tr$b0, tr$r, tr$Nmax, nrow(cam), mean(cam$y > 0), sum(cam$y) / sum(cam$K), mom$m1, mom$m2, sum(ina$y)))
f <- fit_stream_model(inp, list(cam = cam, inat = ina), Nmax = tr$Nmax, silent = TRUE)
cat(sprintf("converged %d pdHess %s  optimise %.0fs  sdreport+draws %.0fs\n", f$conv, f$pdHess, f$t_opt, f$t_sd))
sm <- summarise_draws(f, inp, tr)
pc <- function(x) 100 * (exp(x) - 1)
for (k in c("N", "C", "B", "A")) {
  d <- sm[[k]]
  cat(sprintf("Tier %s: units %d  bias %+.3f %%/yr  RMSE %.3f  cover95 %.3f  cover90 %.3f  mean sd %.3f %%/yr\n", k, nrow(d),
      mean(pc(d$mean) - pc(d$true)), sqrt(mean((pc(d$mean) - pc(d$true))^2)), mean(d$true >= d$q025 & d$true <= d$q975),
      mean(d$true >= d$q05 & d$true <= d$q95), mean(100 * d$sd)))
}
print(f$fixed[c("b0", "mu", "log_sigma_s", "log_sigma_u", "log_sigma_eps", "logit_r", "alpha", "b_pop"), ])
cat("truth: b0", tr$b0, " mu", tr$mu, " logit_r", qlogis(tr$r), " alpha", ina$alpha_true[1], " b_pop", bp, "(on log_pop; fit uses z_log_pop)\n")
saveRDS(list(tr = tr[c("pct", "mu", "b0", "r", "Nmax")], sm = sm, fixed = f$fixed, t = c(f$t_opt, f$t_sd)),
        file.path(Sys.getenv("OUT", tempdir()), sprintf("t01_%s_%s.rds", sp, scen)))
