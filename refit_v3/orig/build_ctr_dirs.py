#!/usr/bin/env python3
"""Build centring-test run dirs on /share. ONLY edits: (1) intensity fn takes theta0c + C_ctr and centres
log(sum(lambda)); (2) theta0 prior line -> theta0c ~ dnorm(theta1*C_ctr, sd=10) + deterministic theta0 (exact same joint
prior, Jacobian 1); (3) monitors add theta0, theta0c, theta1. Bundle copy gets constants_list$C_ctr and init theta0c.
usage: build_ctr_dirs.py <run>=<C> [...]   (writes nothing if a target dir exists)"""
import sys, os, shutil, subprocess
P = "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/HPC"
W = "/share/rwkays/rwkays/ctr_fleet/HPC"
# Decision M2 (2026-11-09): these species MUST start from the campaign-excluded bundle; dir/token gain _excl so the
# bobcat win10 production fit cannot collide with the full-data parity dir. See apply_campaign_exclusion.R.
CAMP = "/share/rwkays/rwkays/ctr_fleet/campaign_excl"
AFFECTED = ("bobcat_", "coyote_", "california_ground_squirrel_", "northern_raccoon_", "red_fox_")
def sub1(s, old, new, n):
    assert s.count(old) == n, (old, s.count(old)); return s.replace(old, new)
for arg in sys.argv[1:]:
    run, C = arg.split("="); C = float(C); src = f"{P}/{run}"
    excl = run.startswith(AFFECTED); tok = f"{run}_ctr" + ("_excl" if excl else ""); dst = f"{W}/{tok}"
    bundle = f"{CAMP}/{run}/input_data_{run}.RDS" if excl else f"{src}/input_data_{run}.RDS"
    assert os.path.exists(bundle), bundle
    assert not os.path.exists(dst), dst
    os.makedirs(dst)
    m = open(f"{src}/HPC_run_model_chunks_chain1.R").read()
    m = sub1(m, "calcIntensity_SVC(", "calcIntensity_SVC_ctr(", 1)
    m = sub1(m, "calcIntensity_noSVC(", "calcIntensity_noSVC_ctr(", 1)
    m = sub1(m, "theta0 = theta0,\n", "theta0c = theta0c,\n          C_ctr = C_ctr,\n", 2)
    m = sub1(m, "  theta0 ~ dnorm(0, sd = 10)\n",
             "  # CENTRING TEST 2026-11-03: theta0c = theta0 + theta1*C_ctr. Prior below == theta0 ~ dnorm(0, sd = 10).\n"
             "  theta0c ~ dnorm(theta1 * C_ctr, sd = 10)\n  theta0 <- theta0c - theta1 * C_ctr\n", 1)
    m = sub1(m, "conf$addMonitors(\"occ_beta\",", "conf$addMonitors(\"theta0\", \"theta0c\", \"theta1\", \"occ_beta\",", 1)
    open(f"{dst}/HPC_run_model_chunks_chain1.R", "w").write(m)
    h = open(f"{src}/integration_helper_v2.R").read()
    add = ""
    for fn in ("calcIntensity_SVC", "calcIntensity_noSVC"):
        i = h.index(f"{fn} <- nimbleFunction("); j = h.index("})", i) + 2
        f = h[i:j].replace(f"{fn} <-", f"{fn}_ctr <-", 1)
        f = sub1(f, "    theta0 = double(0),\n", "    theta0c = double(0),\n    C_ctr = double(0),\n", 1)
        f = sub1(f, "mu <- exp(theta0 + theta1 * log(sum(exp(log_lambda))))",
                 "mu <- exp(theta0c + theta1 * (log(sum(exp(log_lambda))) - C_ctr))", 1)
        add += "\n" + f + "\n"
    open(f"{dst}/integration_helper_v2.R", "w").write(h + "\n# ---- CENTRING TEST 2026-11-03 (only addition) ----" + add)
    shutil.copy(f"{src}/pipeline_helper.R", dst)
    r = (f"b <- readRDS(\"{bundle}\"); C <- {C!r}; "
         "b$constants_list$C_ctr <- C; il <- b$inits_list; stopifnot(!is.null(il$theta0)); "
         "il$theta0c <- il$theta0 + il$theta1 * C; il$theta0 <- NULL; b$inits_list <- il; b$ctr_note <- "
         "\"2026-11-03 centring test: C_ctr added, init theta0c = theta0_init + theta1_init*C; nothing else changed\"; "
         f"saveRDS(b, \"{dst}/input_data_{tok}.RDS\"); cat(\"{run}: C=\", C, \" theta0c init=\", il$theta0c, \"\\n\")")
    subprocess.run(["Rscript", "-e", r], check=True)
    open(f"{dst}/CTR_README.txt", "w").write(f"centring test from {bundle}\nC_ctr = {C!r}\nsee build_ctr_dirs.py docstring\n")
