# t03_oracle_sigma.R -- DIAGNOSTIC: refit with the trend-field scale fixed at the value implied by the TRUE field
# (sqrt(u'Qu/n)). If coverage is then nominal, the under-coverage is the under-estimated field scale.
SS_DIR <- Sys.getenv("SS_DIR", "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims")
source(file.path(SS_DIR, "R/sim_core.R")); tmb_dll()
sp <- Sys.getenv("SP", "bobcat"); inp <- readRDS(file.path(SS_DIR, "inputs", paste0(sp, "_l48.rds")))
mom <- fread(file.path(SS_DIR, "design/cam_moments_l48.csv"))[species == sp]; bp <- fread(file.path(SS_DIR, "design/inat_bpop_l48.csv"))[species == sp, b_pop]
set.seed(as.integer(Sys.getenv("SEED", "1"))); tr <- make_truth(inp, Sys.getenv("SCEN", "m3"), mom)
cam <- sim_camera(tr, inp$cam); ina <- sim_inat(tr, inp, b_pop = bp)
u <- tr$theta - tr$mu; Q <- nicar_Q(inp$adj); sig <- sqrt(as.numeric(t(u) %*% Q %*% u) / length(u))
f <- fit_stream_model(inp, list(cam = cam, inat = ina), Nmax = tr$Nmax, fix_log_sigma_u = log(sig))
sm <- summarise_draws(f, inp, tr); pc <- function(x) 100 * (exp(x) - 1)
cat(sprintf("%s oracle sigma_u %.4f\n", sp, sig))
for (k in c("N", "C", "B", "A")) { d <- sm[[k]]
  cat(sprintf("Tier %s: units %d cover95 %.3f  RMSE %.3f  mean sd %.3f  cor(est,true) %.2f\n", k, nrow(d), mean(d$true >= d$q025 & d$true <= d$q975),
              sqrt(mean((pc(d$mean) - pc(d$true))^2)), mean(100 * d$sd), if (nrow(d) > 2) cor(d$mean, d$true) else NA)) }
