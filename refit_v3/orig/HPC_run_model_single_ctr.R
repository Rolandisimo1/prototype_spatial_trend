# 2026-11-05 CENTRING-FLEET runner: identical to ctr_test runner except PROJ. NITER/NBURNIN come from run_ctr_sbatch.sh.
# 2026-11-03 CENTRING-TEST fork of HPC_run_model_single_scratch.R: only PROJ changed (run dir on /share).
#!/usr/bin/env Rscript
# =============================================================================
# HPC_run_model_single.R -- SINGLE-SHOT, UNINTERRUPTED chain. No chunking.
# -----------------------------------------------------------------------------
# Fork of HPC_run_model_chunks_chain{1,2,3}.R. Arielle's originals and the
# existing chunked scripts are NOT modified -- this is a new file alongside them.
#
# WHY: the chunked framework's save_chain_state()/restore_chain_state() pair
# does not actually restore chain state (Cmcmc$mvSaved is a compiled
# CmodelValues behind an external pointer; saveRDS writes only the R shell, the
# pointer is dead on read-back, and the assignment silently no-ops). An audit
# of 164 chain files found restart-from-inits at 1,132 of 1,234 boundaries with
# ZERO confirmed clean resumes. Running to completion in ONE job means there is
# never a resume boundary, so that defect structurally cannot fire. It also
# removes the multi-day queue wait stacked between rounds.
#
# WHAT IS DELIBERATELY IDENTICAL to the chunked version:
#   - the model code (evaluated straight out of this directory's own
#     HPC_run_model_chunks_chain1.R, so it cannot drift from it)
#   - the input bundle, the monitor list, enableWAIC, and the per-chain seed
#     (set.seed(1000 + chain_id))
# WHAT IS REMOVED: save_chain_state(), restore_chain_state(), the resume
#   branch, and the self-resubmit tail. Nothing else.
#
# BURN-IN: the chunked code ran burnin_once=5000 as a separate Cmcmc$run() and
# then chunk_iter per round. Here it is ONE call with nburnin, which is
# strictly better: a second run() call would default to reset = TRUE and wipe
# the adaptation the burn-in just bought (verified on this build, NIMBLE 1.4.2
# -- RW proposal scale measured going 1 -> 0.157 -> back to 1 across a
# reset=TRUE call). One call keeps adaptation continuous throughout.
#
# ENV: SPECIES (dir/token), CHAIN_ID, NITER (recorded), NBURNIN.
# =============================================================================
library(nimbleEcology)
library(tidyverse)
library(MCMCvis)
library(coda)

PROJ    <- "/share/rwkays/rwkays/ctr_fleet"  # 2026-11-05 centring FLEET: run dirs + bundles on /share
species <- Sys.getenv("SPECIES")
chain_id <- as.integer(Sys.getenv("CHAIN_ID"))
NITER   <- as.integer(Sys.getenv("NITER",   "50000"))
NBURNIN <- as.integer(Sys.getenv("NBURNIN", "5000"))
stopifnot(nzchar(species), !is.na(chain_id), chain_id %in% 1:12)

setwd(file.path(PROJ, "HPC", species))
project_dir <- getwd()
if (file.exists("BUNDLE_REVIEW_REQUIRED")) stop("BUNDLE_REVIEW_REQUIRED present -- bundle not signed off")
source("pipeline_helper.R")
source("integration_helper_v2.R")

cat("=== SINGLE-SHOT run ===\n")
cat("species:", species, " chain:", chain_id,
    " nburnin:", NBURNIN, " niter(recorded):", NITER, "\n")
cat("start:", format(Sys.time()), "\n")

# ---- model code: taken from THIS directory's own chunk script ---------------
# Evaluate only the `model_code_* <- nimbleCode(...)` assignment, so the model
# is byte-identical to what the chunked runs used and cannot silently diverge.
chunk_file <- "HPC_run_model_chunks_chain1.R"
exprs <- parse(file = chunk_file)
tgt <- function(e) {
  if (!(is.call(e) && length(e) >= 3)) return(NA_character_)
  if (!(as.character(e[[1]])[1] %in% c("<-", "=", "<<-"))) return(NA_character_)
  nm <- tryCatch(as.character(e[[2]])[1], error = function(...) NA_character_)
  ok <- is.call(e[[3]]) && identical(as.character(e[[3]][[1]])[1], "nimbleCode")
  if (!is.na(nm) && grepl("^model_code", nm) && ok) nm else NA_character_
}
nms <- vapply(as.list(exprs), tgt, character(1))
hit <- which(!is.na(nms))
stopifnot(length(hit) == 1)
eval(exprs[[hit]])
model_code <- get(nms[hit])
cat("model code:", nms[hit], "(from", chunk_file, ")\n")

# ---- monitors: parsed from the same chunk script, not retyped ---------------
src <- readLines(chunk_file)
i0  <- grep("conf\\$addMonitors\\(", src)[1]
i1  <- i0; while (!grepl("\\)\\s*$", src[i1])) i1 <- i1 + 1
mons <- unlist(regmatches(src[i0:i1], gregexpr('"[^"]+"', src[i0:i1])))
mons <- gsub('"', "", mons)
cat("monitors:", paste(mons, collapse = ", "), "\n")

input_data <- readRDS(paste0("input_data_", species, ".RDS"))

# 2026-11-02 scratch copy: inputs are still READ from the run dir on /rsstu (setwd above); the chain is WRITTEN to
# OUT_DIR on /share scratch, because the /rsstu project share is full. Refuses if a chain exists in either place.
OUT_DIR <- Sys.getenv("OUT_DIR"); stopifnot(nzchar(OUT_DIR), dir.exists(OUT_DIR))
chain_name <- paste0("chain_", species, "_", chain_id, "_single.RDS")
out_file <- file.path(OUT_DIR, chain_name)
if (file.exists(out_file)) stop("output already exists, refusing to overwrite: ", out_file)
if (file.exists(file.path(project_dir, chain_name))) stop("chain already exists in the run dir: ", file.path(project_dir, chain_name))

t0 <- Sys.time()
model <- nimbleModel(model_code,
                     constants = input_data$constants_list,
                     data = list(y = input_data$real_data$y,
                                 y_inat = input_data$inat_y,
                                 inat_effort = input_data$inat_effort),
                     inits = input_data$inits_list,
                     calculate = FALSE)
Cmodel <- compileNimble(model)
conf   <- configureMCMC(model, enableWAIC = TRUE)
do.call(conf$addMonitors, as.list(mons))
mcmc   <- buildMCMC(conf)
Cmcmc  <- compileNimble(mcmc, project = model)
t_build <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("build+compile seconds:", round(t_build, 1), "\n")

set.seed(1000 + chain_id)

t1 <- Sys.time()
cat("running", NBURNIN + NITER, "iterations in ONE call (nburnin =", NBURNIN, ")\n")
Cmcmc$run(niter = NBURNIN + NITER, nburnin = NBURNIN)
t_mcmc <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
cat("mcmc seconds:", round(t_mcmc, 1),
    " sec/iter:", round(t_mcmc / (NBURNIN + NITER), 4), "\n")

samples <- as.matrix(Cmcmc$mvSamples)
cat("samples:", nrow(samples), "x", ncol(samples), "\n")
stopifnot(nrow(samples) == NITER)

waic <- tryCatch(Cmcmc$getWAIC(), error = function(e) {
  cat("WAIC extraction failed:", conditionMessage(e), "\n"); NULL })

saveRDS(list(samples      = samples,
             iter_total   = NITER,
             nburnin      = NBURNIN,
             waic         = waic,
             chain_id     = chain_id,
             species      = species,
             single_shot  = TRUE,
             build_sec    = t_build,
             mcmc_sec     = t_mcmc,
             finished_at  = format(Sys.time())),
        file = out_file)
cat("wrote", out_file, "\n")
cat("end:", format(Sys.time()), "\n")
cat("DONE\n")
