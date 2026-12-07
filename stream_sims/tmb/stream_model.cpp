// =============================================================================
// stream_model.cpp -- integrated multi-stream trend model (stream_sims, Tier A/B/C project).
//
// Shared latent log-abundance per 50 km cell i and year t:
//   log lambda[i,t] = b0 + X[i,] beta + s[i] + theta[i] * tau[t] + eps[i,t]
//   s     ~ near-ICAR(sigma_s)            spatial field (precision tau_s * Q)
//   theta ~ mu + near-ICAR(sigma_u)       cell trend per year on the log scale (reported); mu = mean trend
//   eps   ~ N(0, sigma_eps)               cell x year noise
//   Q = D - W + delta I (delta = 0.01) for cells with neighbours; Q[i,i] = 1 for isolated cells (iid).
// Streams (each switched on by its flag; one likelihood each):
//   camera   Royle-Nichols: N ~ Pois(lambda), detection nights y ~ Bin(K, 1 - (1 - r)^N), summed over N <= Nmax
//   iNat     y ~ Pois(lambda * E * exp(alpha + b_pop * logpop + gamma[t]))   E = all-mammal records (offset);
//            gamma[t] is the iNat-only year term (the sink, gamma[1] = 0); it never enters theta.
//   acoustic detection nights y ~ Bin(K, 1 - exp(-c * lambda))                (call rate x abundance)
//   harvest  H[c,t] ~ Pois(q * off[c,t] * sum_i A[c,i] lambda[i,t])       off = effort x regulation (known, Sim 1)
//   eDNA     detect ~ Bern(1 - (1 - fp) * exp(-qe * lambda))
// The trend is anchored by the unbiased streams because gamma absorbs every common iNat year signal.
// =============================================================================
#include <TMB.hpp>

template<class Type>
Type nicar_lpdf(const vector<Type>& x, const Eigen::SparseMatrix<Type>& Q, Type log_sigma) {
  // log density of x ~ N(0, (tau Q)^-1) up to the constant logdet(Q): 0.5 n log tau - 0.5 tau x'Qx
  Type tau = exp(-2.0 * log_sigma);
  vector<Type> Qx = Q * x.matrix();
  Type quad = (x * Qx).sum();
  return 0.5 * Type(x.size()) * log(tau) - 0.5 * tau * quad - 0.5 * Type(x.size()) * log(2.0 * M_PI);
}

template<class Type>
Type objective_function<Type>::operator() () {
  DATA_INTEGER(I); DATA_INTEGER(T);
  DATA_VECTOR(tau_t);                 // centred year, per year
  DATA_MATRIX(X);                     // I x P
  DATA_SPARSE_MATRIX(Q);              // I x I structure
  DATA_INTEGER(use_cam); DATA_INTEGER(use_inat); DATA_INTEGER(use_ac); DATA_INTEGER(use_hv); DATA_INTEGER(use_ed);
  // camera
  DATA_IVECTOR(cam_i); DATA_IVECTOR(cam_t); DATA_VECTOR(cam_K); DATA_VECTOR(cam_y); DATA_INTEGER(Nmax);
  DATA_IVECTOR(cam_Nmax);   // 2026-12-07: per-site-year RN truncation; length 0 = use the global Nmax for every site-year
  // iNat (long format over cell-years with effort > 0)
  DATA_IVECTOR(in_i); DATA_IVECTOR(in_t); DATA_VECTOR(in_y); DATA_VECTOR(in_logE); DATA_VECTOR(logpop);
  // acoustic
  DATA_IVECTOR(ac_i); DATA_IVECTOR(ac_t); DATA_VECTOR(ac_K); DATA_VECTOR(ac_y);
  // harvest: county-year obs, A = county x cell area weights
  DATA_IVECTOR(hv_c); DATA_IVECTOR(hv_t); DATA_VECTOR(hv_y); DATA_VECTOR(hv_logoff); DATA_SPARSE_MATRIX(A);
  // eDNA
  DATA_IVECTOR(ed_i); DATA_IVECTOR(ed_t); DATA_VECTOR(ed_y);
  // prior on the trend-field scale: 0 = N(-3.5, 2) on log sigma_u (original);
  // 1 = half-Cauchy(0, sig_u_scale) on sigma_u, with the log-sigma Jacobian (density -> 0 as sigma_u -> 0)
  DATA_INTEGER(sig_u_prior); DATA_SCALAR(sig_u_scale);

  PARAMETER(b0); PARAMETER_VECTOR(beta); PARAMETER(mu);
  PARAMETER(log_sigma_s); PARAMETER(log_sigma_u); PARAMETER(log_sigma_eps);
  PARAMETER_VECTOR(s); PARAMETER_VECTOR(theta); PARAMETER_MATRIX(eps);
  PARAMETER(logit_r);
  PARAMETER(alpha); PARAMETER(b_pop); PARAMETER_VECTOR(gamma_free);   // T-1
  PARAMETER(log_c); PARAMETER(log_q); PARAMETER(log_qe); PARAMETER(logit_fp);

  Type nll = 0.0;
  // priors on random effects
  nll -= nicar_lpdf(s, Q, log_sigma_s);
  vector<Type> dev = theta - mu;
  nll -= nicar_lpdf(dev, Q, log_sigma_u);
  Type sd_eps = exp(log_sigma_eps);
  for (int i = 0; i < I; i++) for (int t = 0; t < T; t++) nll -= dnorm(eps(i, t), Type(0), sd_eps, true);
  // weak penalties on hyper-SDs (half-normal-like on log scale keeps them off the boundary)
  nll -= dnorm(log_sigma_s, Type(0), Type(2), true) + dnorm(log_sigma_eps, Type(-2.3), Type(2), true);
  if (sig_u_prior == 0) nll -= dnorm(log_sigma_u, Type(-3.5), Type(2), true);
  else { Type su = exp(log_sigma_u);
    nll -= log(Type(2) / (M_PI * sig_u_scale)) - log(Type(1) + (su / sig_u_scale) * (su / sig_u_scale)) + log_sigma_u; }

  vector<Type> eta0 = X * beta;
  matrix<Type> loglam(I, T);
  for (int i = 0; i < I; i++) for (int t = 0; t < T; t++)
    loglam(i, t) = b0 + eta0(i) + s(i) + theta(i) * tau_t(t) + eps(i, t);

  if (use_cam) {
    Type r = invlogit(logit_r); Type l1mr = log(Type(1) - r);
    for (int k = 0; k < cam_i.size(); k++) {
      Type lam = exp(loglam(cam_i(k), cam_t(k)));
      Type y = cam_y(k), K = cam_K(k);
      Type acc = (y > 0) ? Type(-INFINITY) : dpois(Type(0), lam, true);
      int nk = (cam_Nmax.size() > 0) ? cam_Nmax(k) : Nmax;
      for (int n = 1; n <= nk; n++) {
        Type lq = Type(n) * l1mr;                 // log(1 - p_n)
        Type lp = logspace_sub(Type(0), lq);      // log p_n
        acc = logspace_add(acc, dpois(Type(n), lam, true) + y * lp + (K - y) * lq);
      }
      nll -= acc + lgamma(K + 1) - lgamma(y + 1) - lgamma(K - y + 1);
    }
  }
  vector<Type> gamma(T); gamma(0) = 0; for (int t = 1; t < T; t++) gamma(t) = gamma_free(t - 1);
  if (use_inat) {
    for (int k = 0; k < in_i.size(); k++) {
      Type le = loglam(in_i(k), in_t(k)) + in_logE(k) + alpha + b_pop * logpop(in_i(k)) + gamma(in_t(k));
      nll -= dpois(in_y(k), exp(le), true);
    }
  }
  if (use_ac) {
    Type c = exp(log_c);
    for (int k = 0; k < ac_i.size(); k++) {
      Type m = c * exp(loglam(ac_i(k), ac_t(k)));
      Type lq = -m, lp = logspace_sub(Type(0), lq);
      nll -= ac_y(k) * lp + (ac_K(k) - ac_y(k)) * lq + lgamma(ac_K(k) + 1) - lgamma(ac_y(k) + 1) - lgamma(ac_K(k) - ac_y(k) + 1);
    }
  }
  if (use_hv) {
    matrix<Type> lam = loglam.array().exp().matrix();
    matrix<Type> cty = A * lam;                     // county x year abundance index
    for (int k = 0; k < hv_c.size(); k++)
      nll -= dpois(hv_y(k), exp(log_q + hv_logoff(k)) * cty(hv_c(k), hv_t(k)), true);
  }
  if (use_ed) {
    Type qe = exp(log_qe), fp = invlogit(logit_fp);
    for (int k = 0; k < ed_i.size(); k++) {
      Type lq = log(Type(1) - fp) - qe * exp(loglam(ed_i(k), ed_t(k)));   // log P(no detection)
      nll -= ed_y(k) > 0 ? logspace_sub(Type(0), lq) : lq;
    }
  }
  REPORT(gamma);
  return nll;
}
