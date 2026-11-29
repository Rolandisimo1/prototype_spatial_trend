// =============================================================================
// mirror_v3.cpp -- TMB mirror of the NIMBLE v3 simulation models, for the Laplace-vs-MCMC check (Stage 2).
// Same likelihoods and fields as model_code_national_scalar.R (regional = 0) and
// model_code_ecoregion_camanchored.R (regional = 1):
//   camera  occupancy: cloglog(psi_i) = a[cell_i] + MWMT_i W[cell_i] + MCMT_i C[cell_i] + occ_covars_i beta
//                                       + (year_beta + year_region[r_i]) * year_occ_i
//           cloglog(p_ij) = link_det + p_beta1 yday_ij + p_beta2 yday_ij^2 + p_beta3 canopy_i + p_beta4 log_roaddist_i
//   iNat    NB(mean = E * mu, var = mean + k mean^2), mu = exp(theta0 + theta1 log sum_sub exp(eta_sub)),
//           eta_sub = a[c100] + x beta + MWMT W + MCMT C + (year_beta + year_var + year_effect[c100]) * year_vals[t]
//           year_effect = year_region[r] + year_region_var[r] (regional model only)
//   fields  a, W, C ~ ICAR(tau) on the cell100 graph (improper, no extra intercept, as dcar_normal)
// Priors carried over: occ_beta, p_beta N(0,5); det_intercept U(0,1); intercept/W/C tau Gamma(0.1,0.1);
// theta0 N(0,10); theta1 N(1,1); overdisp Gamma(1, scale 5); sigma_region, sigma_region_var Exp(1).
// year_beta and year_var are left flat (their NIMBLE prior N(0, sigma), sigma ~ U(0,2), has a marginal density that is
// unbounded at 0, which a mode-based fit cannot use); with this much data the posterior is likelihood-dominated.
// Fixed effects are estimated by Laplace marginal likelihood + log prior (MAP in the fixed effects).
// =============================================================================
#include <TMB.hpp>

template<class Type>
Type icar_lpdf(const vector<Type>& x, const Eigen::SparseMatrix<Type>& Q, Type log_tau, int n_comp) {
  vector<Type> Qx = Q * x.matrix();
  return 0.5 * Type(x.size() - n_comp) * log_tau - 0.5 * exp(log_tau) * (x * Qx).sum();
}

template<class Type>
Type objective_function<Type>::operator() () {
  DATA_INTEGER(regional); DATA_INTEGER(hasSVC); DATA_INTEGER(inat_on);
  DATA_SPARSE_MATRIX(Q); DATA_INTEGER(n_comp);
  // camera
  DATA_IVECTOR(J); DATA_MATRIX(y); DATA_MATRIX(yday); DATA_VECTOR(canopy); DATA_VECTOR(roaddist);
  DATA_MATRIX(occX); DATA_VECTOR(MWMT); DATA_VECTOR(MCMT); DATA_IVECTOR(cell); DATA_VECTOR(year_occ); DATA_IVECTOR(region_site);
  // iNat
  DATA_MATRIX(y_inat); DATA_MATRIX(inat_use); DATA_MATRIX(effort);
  DATA_ARRAY(xdat);                    // nsub x P x nyear
  DATA_MATRIX(MWMT_inat); DATA_MATRIX(MCMT_inat);
  DATA_IVECTOR(sub_start); DATA_IVECTOR(sub_end); DATA_IVECTOR(inat_cell100); DATA_VECTOR(year_vals);
  DATA_IVECTOR(region_c100); DATA_INTEGER(nregion);

  PARAMETER_VECTOR(a); PARAMETER_VECTOR(Wf); PARAMETER_VECTOR(Cf);
  PARAMETER(log_tau_a); PARAMETER(log_tau_W); PARAMETER(log_tau_C);
  PARAMETER_VECTOR(beta); PARAMETER_VECTOR(p_beta); PARAMETER(logit_det);
  PARAMETER(theta0); PARAMETER(theta1); PARAMETER(log_k);
  PARAMETER(year_beta); PARAMETER(year_var);
  PARAMETER_VECTOR(year_region); PARAMETER_VECTOR(year_region_var);
  PARAMETER(log_sig_r); PARAMETER(log_sig_rv);

  Type nll = 0;
  // fields + tau priors (Gamma(0.1, rate 0.1) on tau, with the log-tau Jacobian)
  nll -= icar_lpdf(a, Q, log_tau_a, n_comp);
  nll -= dgamma(exp(log_tau_a), Type(0.1), Type(10.0), true) + log_tau_a;
  if (hasSVC) {
    nll -= icar_lpdf(Wf, Q, log_tau_W, n_comp) + dgamma(exp(log_tau_W), Type(0.1), Type(10.0), true) + log_tau_W;
    nll -= icar_lpdf(Cf, Q, log_tau_C, n_comp) + dgamma(exp(log_tau_C), Type(0.1), Type(10.0), true) + log_tau_C;
  }
  for (int k = 0; k < beta.size(); k++) nll -= dnorm(beta(k), Type(0), Type(5), true);
  for (int k = 0; k < 4; k++) nll -= dnorm(p_beta(k), Type(0), Type(5), true);
  Type det = invlogit(logit_det); nll -= log(det) + log(Type(1) - det);          // U(0,1) Jacobian
  Type link_det = log(-log(Type(1) - det));
  nll -= dnorm(theta0, Type(0), Type(10), true) + dnorm(theta1, Type(1), Type(1), true);
  Type k_od = exp(log_k); nll -= dgamma(k_od, Type(1), Type(5), true) + log_k;
  if (regional) {
    Type sr = exp(log_sig_r), srv = exp(log_sig_rv);
    nll -= dexp(sr, Type(1), true) + log_sig_r + dexp(srv, Type(1), true) + log_sig_rv;
    for (int r = 0; r < nregion; r++) nll -= dnorm(year_region(r), Type(0), sr, true) + dnorm(year_region_var(r), Type(0), srv, true);
  }
  // camera occupancy
  vector<Type> xb = occX * beta;
  for (int i = 0; i < J.size(); i++) {
    int c = cell(i);
    Type trend = year_beta + (regional ? year_region(region_site(i)) : Type(0));
    Type eta = a(c) + xb(i) + trend * year_occ(i);
    if (hasSVC) eta += MWMT(i) * Wf(c) + MCMT(i) * Cf(c);
    Type lpsi = logspace_sub(Type(0), -exp(eta)), l1psi = -exp(eta);
    Type lpy = 0; bool any = false;
    for (int j = 0; j < J(i); j++) {
      Type ep = link_det + p_beta(0) * yday(i, j) + p_beta(1) * yday(i, j) * yday(i, j) + p_beta(2) * canopy(i) + p_beta(3) * roaddist(i);
      Type lp = logspace_sub(Type(0), -exp(ep)), l1p = -exp(ep);
      if (y(i, j) > 0) { lpy += lp; any = true; } else lpy += l1p;
    }
    nll -= any ? (lpsi + lpy) : logspace_add(lpsi + lpy, l1psi);
  }
  // iNat
  if (inat_on) {
    int G = y_inat.rows(), T = y_inat.cols(), P = beta.size();
    for (int g = 0; g < G; g++) {
      int c = inat_cell100(g);
      Type ye = regional ? (year_region(region_c100(c)) + year_region_var(region_c100(c))) : Type(0);
      for (int t = 0; t < T; t++) {
        if (inat_use(g, t) < 0.5) continue;
        Type lse = Type(-INFINITY);
        for (int s = sub_start(g); s <= sub_end(g); s++) {
          Type e = a(c) + (year_beta + year_var + ye) * year_vals(t);
          for (int k = 0; k < P; k++) e += xdat(s, k, t) * beta(k);
          if (hasSVC) e += MWMT_inat(s, t) * Wf(c) + MCMT_inat(s, t) * Cf(c);
          lse = logspace_add(lse, e);
        }
        Type m = effort(g, t) * exp(theta0 + theta1 * lse);
        nll -= dnbinom2(y_inat(g, t), m, m + k_od * m * m, true);
      }
    }
  }
  ADREPORT(year_beta);
  Type total_var_beta = year_beta + year_var; ADREPORT(total_var_beta);
  if (regional) { vector<Type> rep_region = year_beta + year_region; ADREPORT(rep_region); }
  return nll;
}
