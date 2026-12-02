# =============================================================================
# model_code_v3_national_scalar_ctr.R -- REFIT v3 (branch refit-covariates-v3).
# Fork of the CENTRED production model block (ctr_fleet run dirs,
# HPC_run_model_chunks_chain1.R as written by build_ctr_dirs.py). Neither
# model_code_national_scalar.R nor any fitted run dir is edited.
# Changes, all in REFIT_LOG.md:
#   STEP 0  one SVC flag: has_SVC (the iNat block used hasSVC).
#   STEP 5  iNat-only population reporting term at the cell50 level, OUTSIDE the
#           theta1 coupling:
#             log mu[g,t] = theta0 + theta1 * log(sum lambda) + inat_b1*pop50[g] + inat_b2*pop50_sq[g]
#           pop50 = mean over the cell50's sub-cells of the clamped, standardised
#           log_pop, centred at the camera-site mean (same constant as log_pop_sq);
#           pop50_sq = pop50^2. Controlled by the constant use_inat_pop_bias
#           (FALSE -> pop_eff = 0, the old intensity exactly).
#   STEP 6  occ_beta prior SD is the constant vector occ_beta_sd (5 for every
#           term, 1 for log_pop_sq, water_x_cwd, forest_x_mwmt); inat_b1, inat_b2
#           ~ dnorm(0, sd = 1).
#   inat_on (constant 1/0): 0 builds the camera-only control from the same file
#           (no iNat intensity or likelihood; year_var, theta, overdisp prior-only).
#   FEATURE (2026-12-02): use_feature (constant) adds feat_beta[1:2] x (feat_tr, feat_unk) to cloglog(p).
# Requires constants: has_SVC, use_inat_pop_bias, inat_on, use_feature, occ_beta_sd, C_ctr,
# and pop50 / pop50_sq when use_inat_pop_bias.
# =============================================================================
model_code_v3_national_scalar_ctr <- nimbleCode({

  if (inat_on) {
    for (g in 1:ncell50) {
      if (use_inat_pop_bias) {
        pop_eff[g] <- inat_b1 * pop50[g] + inat_b2 * pop50_sq[g]
      } else {
        pop_eff[g] <- 0
      }
      for (t in 1:nyear) {
        if (has_SVC) {
          mu[g,t] <- calcIntensity_SVC_ctr(
            intensity_intercept = link_occ_intercept[inat_cell100[g]],
            theta0c = theta0c,
            C_ctr = C_ctr,
            theta1 = theta1,
            MWMT_effect = MWMT_effect[inat_cell100[g]],
            MCMT_effect = MCMT_effect[inat_cell100[g]],
            beta = occ_beta[1:numOccCovars],
            xdat = xdat_inat[inat_cell50_start[g]:inat_cell50_end[g], 1:numOccCovars, t],
            MWMT_dat = MWMT_inat[inat_cell50_start[g]:inat_cell50_end[g], t],
            MCMT_dat = MCMT_inat[inat_cell50_start[g]:inat_cell50_end[g], t],
            year_dat = year_vals[t],
            total_var_beta = total_var_beta,
            pop_term = pop_eff[g]
          )
        } else {
          mu[g,t] <- calcIntensity_noSVC_ctr(
            intensity_intercept = link_occ_intercept[inat_cell100[g]],
            theta0c = theta0c,
            C_ctr = C_ctr,
            theta1 = theta1,
            beta = occ_beta[1:numOccCovars],
            xdat = xdat_inat[inat_cell50_start[g]:inat_cell50_end[g], 1:numOccCovars, t],
            year_dat = year_vals[t],
            total_var_beta = total_var_beta,
            pop_term = pop_eff[g]
          )
        }
      }
    }

    for (t in 1:nyear) {
      for (k in 1:n_cells_year[t]) {
        y_inat[inat_cells_by_year[k,t],t] ~ dnbinom(size = 1 / overdisp_inat,
                                                    prob = 1 / (1 + overdisp_inat * inat_effort[inat_cells_by_year[k,t],t] *
                                                                  mu[inat_cells_by_year[k,t],t]))
      }
    }
  }

  # Camera detection submodel -- unchanged
  for (i in 1:nsite) {
    # FEATURE TYPE (Roland 2026-12-02): categorical detection covariate, reference level "none";
    # feat_tr = on trail or road, feat_unk = unknown/other. use_feature = FALSE -> 0 (the old detection model exactly).
    if (use_feature) {
      feat_eff[i] <- feat_beta[1] * feat_tr[i] + feat_beta[2] * feat_unk[i]
    } else {
      feat_eff[i] <- 0
    }
    for (j in 1:J[i]) {
      cloglog(p[i, j]) <- link_det_intercept +
        p_beta[1] * yday[i, j] +
        p_beta[2] * yday[i, j]^2 +
        p_beta[3] * canopy_height[i] +
        p_beta[4] * log_roaddist[i] +
        feat_eff[i]
    }

    if (has_SVC) {
      cloglog(psi[i]) <- link_occ_intercept[cell[i]] +
        MWMT[i] * MWMT_effect[cell[i]] +
        MCMT[i] * MCMT_effect[cell[i]] +
        inprod(occ_beta[1:numOccCovars], occ_covars[i, 1:numOccCovars]) +
        year_beta * year_occ[i]
    } else {
      cloglog(psi[i]) <- link_occ_intercept[cell[i]] +
        inprod(occ_beta[1:numOccCovars], occ_covars[i, 1:numOccCovars]) +
        year_beta * year_occ[i]
    }

    y[i, 1:J[i]] ~ dOcc_v(probOcc = psi[i], probDetect = p[i, 1:J[i]], len = J[i])
  }

  for (i in 1:numOccCovars) {
    if (prior_type == "Normal") {
      occ_beta[i] ~ dnorm(0, sd = occ_beta_sd[i])   # STEP 6
    } else if (prior_type == "Laplace") {
      occ_beta[i] ~ ddexp(0, scale = lambda[interaction_group[i]])
    }
  }

  for (i in 1:4) {
    p_beta[i] ~ dnorm(0, sd = 5)
  }
  if (use_feature) {
    for (k in 1:2) {
      feat_beta[k] ~ dnorm(0, sd = 5)
    }
  }

  det_intercept ~ dunif(0, 1)
  link_det_intercept <- cloglog(det_intercept)

  link_occ_intercept[1:ncell100] ~ dcar_normal(adj = adj[1:nadj], num = num[1:nnum], tau = intercept_tau)
  intercept_tau ~ dgamma(0.1, 0.1)

  if (has_SVC) {
    MWMT_effect[1:ncell100] ~ dcar_normal(adj = adj[1:nadj], num = num[1:nnum], tau = MWMT_tau)
    MCMT_effect[1:ncell100] ~ dcar_normal(adj = adj[1:nadj], num = num[1:nnum], tau = MCMT_tau)
    MWMT_tau ~ dgamma(0.1, 0.1)
    MCMT_tau ~ dgamma(0.1, 0.1)
  }

  # Centred intensity intercept (exact reparameterisation of theta0 ~ dnorm(0, sd = 10))
  theta0c ~ dnorm(theta1 * C_ctr, sd = 10)
  theta0 <- theta0c - theta1 * C_ctr
  theta1 ~ dnorm(1, sd = 1)

  overdisp_inat ~ dgamma(shape = 1, scale = 5)

  if (use_inat_pop_bias) {
    inat_b1 ~ dnorm(0, sd = 1)   # STEP 6
    inat_b2 ~ dnorm(0, sd = 1)
  }

  # Temporal trend -- unchanged
  year_beta ~ dnorm(0, sd = sigma_year_beta)
  year_var ~ dnorm(0, sd = sigma_year_var)
  total_var_beta <- year_beta + year_var
  sigma_year_beta ~ dunif(0, 2)
  sigma_year_var ~ dunif(0, 2)

  snr <- year_beta / year_var
  trend_robust_indicator <- step(snr - 1)
})
