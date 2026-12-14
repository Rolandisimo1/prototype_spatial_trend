# compile_tmb.R -- compile the stream_sims TMB templates once (run on a compute node before any fitting array).
SS_DIR <- Sys.getenv("SS_DIR", file.path(Sys.getenv("HOME"), "isdm/stream_sims"))
for (m in c("stream_model", "mirror_v3")) {
  TMB::compile(file.path(SS_DIR, "tmb", paste0(m, ".cpp")), flags = "-O2", framework = "TMBad")
  dyn.load(TMB::dynlib(file.path(SS_DIR, "tmb", m))); cat("compiled and loaded", m, "\n")
}
