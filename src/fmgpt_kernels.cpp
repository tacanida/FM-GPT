// FM-GPT Gibbs sampler kernels.
//
// Notation follows Canida et al. (2026):
//   Y_tilde  augmented response (n2 x q),  psi  Polya-Gamma / precision weights (n2 x q)
//   Lambda   loadings (q x m),  F  factor scores (n2 x m)
//   X_hat    GReX (n2 x p),  B = b o (I_beta 1' o U_beta)  gene effects (p x m)
//   W        precision of the factor residuals (m x m); fmgpt() passes I_m, the
//            kernels accept any symmetric positive definite W
//   gamma    cis-SNP weights (Eq. 1), I_gamma their inclusion indicators
//
// All random numbers come from R's RNG (R::norm_rand / R::unif_rand / R::rgamma),
// so results are reproducible with set.seed(). arma::randn is deliberately not
// used: it does not draw from R's RNG.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

namespace {

inline double softplus(double x) {
  return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
}

inline double plogis_safe(double x) {
  return x >= 0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
}

inline int rbern_logit(double logit) {
  return R::unif_rand() < plogis_safe(logit) ? 1 : 0;
}

// Draw from N(P^{-1} h, P^{-1}) given precision P and linear term h.
inline arma::vec rmvn_canonical(const arma::mat& P, const arma::vec& h) {
  arma::mat L;
  if (!arma::chol(L, P, "lower")) {
    arma::mat Pj = P;
    Pj.diag() += 1e-8 * std::max(1.0, arma::mean(P.diag()));
    if (!arma::chol(L, Pj, "lower")) Rcpp::stop("precision matrix is not positive definite");
  }
  arma::vec mu = arma::solve(arma::trimatu(L.t()), arma::solve(arma::trimatl(L), h));
  arma::vec z(h.n_elem);
  for (arma::uword i = 0; i < h.n_elem; ++i) z(i) = R::norm_rand();
  return mu + arma::solve(arma::trimatu(L.t()), z);
}

inline double logit(double p) { return std::log(p) - std::log1p(-p); }

inline arma::vec rnorm_vec(arma::uword n) {
  arma::vec z(n);
  for (arma::uword i = 0; i < n; ++i) z(i) = R::norm_rand();
  return z;
}

}  // namespace

//' Update factor scores F (Eq. 2-3)
//'
//' F_i | rest ~ N(P_i^{-1} (Lambda' diag(psi_i) e_i + W m_i), P_i^{-1}),
//' P_i = Lambda' diag(psi_i) Lambda + W, where e_i is the augmented response
//' minus intercepts/covariates/u and m_i = B' x_hat_i (+ alpha' c_i).
//'
//' `cont` and `disc` are the 0-based columns with a weight shared by every
//' individual (continuous phenotypes, psi_ik = 1 / tau_k^2) and with
//' individual weights (Polya-Gamma). The shared part of P_i and h_i is formed
//' once; the discrete phenotypes enter as rank-one terms
//' psi_ik lambda_k lambda_k', accumulated for all i by one matrix product on
//' the packed lower triangle. With no discrete phenotype one Cholesky
//' factorization serves every i. Each F_i uses m N(0,1) draws in the order
//' i = 1..n, so the result does not depend on how the columns are split.
//' @noRd
// [[Rcpp::export]]
arma::mat update_F_cpp(const arma::mat& E, const arma::mat& psi,
                       const arma::mat& Lambda, const arma::mat& prior_mean,
                       const arma::mat& W, const arma::uvec& cont,
                       const arma::uvec& disc) {
  const arma::uword n = E.n_rows, m = Lambda.n_cols, qd = disc.n_elem;
  // shared part: P0 = W + Lambda_c' diag(psi_c) Lambda_c, H = E_c diag(psi_c) Lambda_c + M W
  arma::mat P0 = W;
  arma::mat H = prior_mean * W;  // n x m
  if (cont.n_elem > 0) {
    arma::mat Lc = Lambda.rows(cont);
    arma::rowvec psi0 = psi.row(0);
    arma::vec pc = psi0.elem(cont);
    arma::mat Lcw = Lc.each_col() % pc;
    P0 += Lc.t() * Lcw;
    H += E.cols(cont) * Lcw;
  }
  if (qd == 0) {
    arma::mat L;
    if (!arma::chol(L, P0, "lower")) Rcpp::stop("F precision not positive definite");
    arma::mat Lt = L.t();
    arma::mat Mu = arma::solve(arma::trimatu(Lt), arma::solve(arma::trimatl(L), H.t()));
    arma::mat Z(m, n);
    for (arma::uword i = 0; i < n; ++i) Z.col(i) = rnorm_vec(m);
    arma::mat F = (Mu + arma::solve(arma::trimatu(Lt), Z)).t();
    return F;
  }
  const arma::uword tri = m * (m + 1) / 2;
  arma::mat Ht = H.t();  // m x n, column i is h_i
  {
    arma::mat Ld = Lambda.rows(disc).t();     // m x qd, column k is lambda_k
    arma::mat psid = psi.cols(disc);          // n x qd
    arma::mat EwT = (psid % E.cols(disc)).t();
    Ht += Ld * EwT;
    arma::mat OP(tri, qd);                     // packed lambda_k lambda_k'
    for (arma::uword k = 0; k < qd; ++k) {
      arma::uword t = 0;
      for (arma::uword c = 0; c < m; ++c)
        for (arma::uword r = c; r < m; ++r) OP(t++, k) = Ld(r, k) * Ld(c, k);
    }
    arma::mat PsiT = psid.t();                 // qd x n
    arma::mat Pp = OP * PsiT;                  // tri x n, packed sum_k psi_ik lambda_k lambda_k'
    arma::vec p0(tri);
    {
      arma::uword t = 0;
      for (arma::uword c = 0; c < m; ++c)
        for (arma::uword r = c; r < m; ++r) p0(t++) = P0(r, c);
    }
    arma::mat F(n, m);
    std::vector<double> L(m * m), y(m);
    for (arma::uword i = 0; i < n; ++i) {
      const double* pp = Pp.colptr(i);
      const double* hi = Ht.colptr(i);
      arma::uword t = 0;
      for (arma::uword c = 0; c < m; ++c)
        for (arma::uword r = c; r < m; ++r, ++t) L[r + c * m] = p0[t] + pp[t];
      // in-place lower Cholesky P_i = L L'
      for (arma::uword j = 0; j < m; ++j) {
        double d = L[j + j * m];
        for (arma::uword k = 0; k < j; ++k) d -= L[j + k * m] * L[j + k * m];
        if (!(d > 0.0)) Rcpp::stop("F precision not positive definite");
        d = std::sqrt(d);
        L[j + j * m] = d;
        for (arma::uword r = j + 1; r < m; ++r) {
          double v = L[r + j * m];
          for (arma::uword k = 0; k < j; ++k) v -= L[r + k * m] * L[j + k * m];
          L[r + j * m] = v / d;
        }
      }
      // F_i = L'^{-1} (L^{-1} h_i + z)
      for (arma::uword r = 0; r < m; ++r) {
        double v = hi[r];
        for (arma::uword k = 0; k < r; ++k) v -= L[r + k * m] * y[k];
        y[r] = v / L[r + r * m];
      }
      for (arma::uword r = 0; r < m; ++r) y[r] += R::norm_rand();
      for (arma::uword r = m; r-- > 0;) {
        double v = y[r];
        for (arma::uword k = r + 1; k < m; ++k) v -= L[k + r * m] * F(i, k);
        F(i, r) = v / L[r + r * m];
      }
    }
    return F;
  }
}

//' Update loading rows lambda_k (BD step 1)
//'
//' lambda_k | rest ~ N(P^{-1} F' diag(psi_k) e_k, P^{-1}),
//' P = diag(phi_k * eta) + F' diag(psi_k) F.
//' @noRd
// [[Rcpp::export]]
arma::mat update_Lambda_cpp(const arma::mat& E, const arma::mat& psi,
                            const arma::mat& F, const arma::mat& phi,
                            const arma::vec& eta, const LogicalVector& const_psi) {
  const arma::uword q = E.n_cols, m = F.n_cols;
  arma::mat Lambda(q, m);
  arma::mat FtF = F.t() * F;
  for (arma::uword k = 0; k < q; ++k) {
    arma::mat P;
    arma::vec h;
    if (const_psi[k]) {
      double w = psi(0, k);
      P = w * FtF;
      h = w * (F.t() * E.col(k));
    } else {
      arma::mat Fw = F.each_col() % psi.col(k);
      P = F.t() * Fw;
      h = Fw.t() * E.col(k);
    }
    P.diag() += phi.row(k).t() % eta;
    Lambda.row(k) = rmvn_canonical(P, h).t();
  }
  return Lambda;
}

//' Spike-and-slab loadings: lambda_kl = z_kl * lambdatilde_kl
//'
//' Prior: lambdatilde_kl ~ N(0, v_kl), v_kl = 1 / (phi_kl eta_l) (the MGP
//' prior), z_kl ~ Bernoulli(rho_l). For each row k, with
//' P = F' diag(psi_k) F and h = F' diag(psi_k) e_k:
//'
//' 1. For l = 1..m in turn, a joint draw of (z_kl, lambdatilde_kl) given the
//'    row's other loadings: z_kl with lambdatilde_kl integrated out,
//'      log odds = logit(rho_l) - 0.5 log(1 + a v) + b^2 v / (2 (1 + a v)),
//'      a = P_ll,  b = h_l - sum_{j != l} P_lj lambda_kj,
//'    then lambdatilde_kl | z_kl: N(b / (a + 1/v), 1 / (a + 1/v)) if z_kl = 1,
//'    its prior N(0, v) if z_kl = 0. Drawing lambdatilde_kl right after z_kl
//'    keeps the next element's update conditional on a current lambda_kl
//'    (a valid, partially collapsed Gibbs step).
//' 2. A joint draw of the included lambdatilde_kS (S = {l : z_kl = 1}) from
//'    their Gaussian full conditional (precision P_SS + diag(1/v_S)), which
//'    helps when loadings of one row are correlated.
//' Returns Lambda, Lambdatilde and Z.
//' @noRd
// [[Rcpp::export]]
List update_Lambda_ss_cpp(const arma::mat& E, const arma::mat& psi,
                          const arma::mat& F, const arma::mat& phi,
                          const arma::vec& eta, const arma::vec& rho,
                          arma::mat Z, arma::mat Lt, const LogicalVector& const_psi) {
  const arma::uword q = E.n_cols, m = F.n_cols;
  arma::mat Lambda(q, m);
  arma::mat FtF = F.t() * F;
  arma::vec lrho(m);
  for (arma::uword l = 0; l < m; ++l) lrho(l) = logit(rho(l));
  for (arma::uword k = 0; k < q; ++k) {
    arma::mat P;
    arma::vec h;
    if (const_psi[k]) {
      double w = psi(0, k);
      P = w * FtF;
      h = w * (F.t() * E.col(k));
    } else {
      arma::mat Fw = F.each_col() % psi.col(k);
      P = F.t() * Fw;
      h = Fw.t() * E.col(k);
    }
    arma::vec v = 1.0 / (phi.row(k).t() % eta);
    arma::vec lam = (Z.row(k) % Lt.row(k)).t();
    for (arma::uword l = 0; l < m; ++l) {
      const double a = P(l, l);
      const double b = h(l) - arma::dot(P.col(l), lam) + a * lam(l);
      const double av = a * v(l);
      const double lo = lrho(l) - 0.5 * std::log1p(av) + 0.5 * b * b * v(l) / (1.0 + av);
      const int z = rbern_logit(lo);
      Z(k, l) = z;
      if (z == 1) {
        const double prec = a + 1.0 / v(l);
        Lt(k, l) = b / prec + R::norm_rand() / std::sqrt(prec);
        lam(l) = Lt(k, l);
      } else {
        Lt(k, l) = std::sqrt(v(l)) * R::norm_rand();
        lam(l) = 0.0;
      }
    }
    arma::uvec S = arma::find(Z.row(k).t() > 0.5);
    if (S.n_elem > 0) {
      arma::mat PS = P.submat(S, S);
      PS.diag() += 1.0 / v.elem(S);
      arma::vec hS = h.elem(S);
      arma::vec draw = rmvn_canonical(PS, hS);
      for (arma::uword i = 0; i < S.n_elem; ++i) Lt(k, S(i)) = draw(i);
    }
    Lambda.row(k) = Z.row(k) % Lt.row(k);
  }
  return List::create(_["Lambda"] = Lambda, _["Lambdatilde"] = Lt, _["Z"] = Z);
}

//' Sequential update of (b_j, I_j, U_j.) for every gene (Eq. 2)
//'
//' Uses only the sufficient statistics S_xx = X_hat' X_hat and
//' S_xg = X_hat' G, where G = F - C alpha (factor-level covariates) or F.
//' For gene j with residual cross-product r_j = X_hat_j'(G - X_hat_{-j} B_{-j}),
//' c_j = X_hat_j' X_hat_j and D_j = diag(I_j U_j.):
//'   b_j | rest ~ N(P^{-1} D W r_j, P^{-1}),  P = c_j D W D + W / s2   (exact for any W)
//'   log-odds for an indicator = logit(pi) + ll(beta_1) - ll(beta_0),
//'   ll(beta) = -0.5 c_j beta' W beta + beta' W r_j.
//' @noRd
// [[Rcpp::export]]
List update_B_block_cpp(const arma::mat& S_xx, const arma::mat& S_xg,
                        arma::mat b, arma::vec I_beta, arma::mat U_beta,
                        const arma::mat& W, double s2, double pi1, double pi2) {
  const arma::uword p = b.n_rows, m = b.n_cols;
  arma::mat B = b % U_beta;
  B.each_col() %= I_beta;
  const double lpi1 = logit(pi1), lpi2 = logit(pi2);
  for (arma::uword j = 0; j < p; ++j) {
    const double c = S_xx(j, j);
    // r_j = S_xg[j,] - sum_{k != j} S_xx[j,k] B[k,]
    arma::rowvec r = S_xg.row(j) - S_xx.row(j) * B + c * B.row(j);
    arma::vec Wr = W * r.t();

    // --- b_j | indicators, rest
    arma::vec z = I_beta(j) * U_beta.row(j).t();
    arma::mat P = W / s2;
    P += c * (W % (z * z.t()));
    arma::vec h = z % Wr;
    b.row(j) = rmvn_canonical(P, h).t();

    // --- I_j | b_j, U_j, rest
    arma::vec beta1 = U_beta.row(j).t() % b.row(j).t();
    double ll1 = -0.5 * c * arma::as_scalar(beta1.t() * W * beta1) + arma::dot(beta1, Wr);
    I_beta(j) = rbern_logit(lpi1 + ll1);

    // --- U_jl | b_j, I_j, rest  (prior draw when I_j = 0)
    for (arma::uword l = 0; l < m; ++l) {
      if (I_beta(j) == 0) {
        U_beta(j, l) = R::unif_rand() < pi2 ? 1.0 : 0.0;
        continue;
      }
      arma::vec bon = U_beta.row(j).t() % b.row(j).t();
      bon(l) = b(j, l);
      arma::vec boff = bon;
      boff(l) = 0.0;
      double llon = -0.5 * c * arma::as_scalar(bon.t() * W * bon) + arma::dot(bon, Wr);
      double lloff = -0.5 * c * arma::as_scalar(boff.t() * W * boff) + arma::dot(boff, Wr);
      U_beta(j, l) = rbern_logit(lpi2 + llon - lloff);
    }
    B.row(j) = I_beta(j) * (U_beta.row(j) % b.row(j));
  }
  return List::create(_["b"] = b, _["I_beta"] = I_beta, _["U_beta"] = U_beta, _["B"] = B);
}

namespace {
// log(exp(a) + exp(b)), safe when either is -Inf
inline double log_add_exp(double a, double b) {
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  return a > b ? a + std::log1p(std::exp(b - a)) : b + std::log1p(std::exp(a - b));
}
}  // namespace

//' Collapsed block update of (b_j, I_j, U_j.) for every gene (Eq. 2, W = I_m)
//'
//' Draws gene j's block jointly from its full conditional, with b_j and U_j
//' integrated out of the draw of I_j and b_j integrated out of the draw of
//' U_j. With W = I the factors are independent given the rest, so for factor l,
//' r_jl = X_hat_j'(G_l - X_hat_{-j} B_{-j,l}) and c_j = X_hat_j' X_hat_j:
//'   BF_jl = (1 + c_j s2)^{-1/2} exp(r_jl^2 s2 / (2 (1 + c_j s2)))
//'   P(I_j = 1 | rest) = pi1 A_j / (pi1 A_j + 1 - pi1),  A_j = prod_l (1 - pi2 + pi2 BF_jl)
//'   U_jl | I_j = 1 ~ Bern(pi2 BF_jl / (1 - pi2 + pi2 BF_jl)), independent over l
//'   b_jl | I_j U_jl = 1 ~ N(s2 r_jl / (1 + c_j s2), s2 / (1 + c_j s2)), else N(0, s2)
//'   (U_j. and b_j are prior draws when I_j = 0).
//' Also returns the Rao-Blackwellized inclusion probability of each gene,
//' P(I_j = 1 and some U_jl = 1 | rest) =
//'   pi1 (A_j - (1 - pi2)^m) / (pi1 A_j + 1 - pi1),
//' evaluated at the state just before gene j's update (a stationary state of
//' the systematic scan), whose average over draws estimates the PIP.
//' @noRd
// [[Rcpp::export]]
List update_B_collapsed_cpp(const arma::mat& S_xx, const arma::mat& S_xg,
                            arma::mat b, arma::vec I_beta, arma::mat U_beta,
                            double s2, double pi1, double pi2) {
  const arma::uword p = b.n_rows, m = b.n_cols;
  arma::mat B = b % U_beta;
  B.each_col() %= I_beta;
  arma::vec pip_rb(p);
  const double lpi1 = std::log(pi1), l1mpi1 = std::log1p(-pi1);
  const double lpi2 = std::log(pi2), l1mpi2 = std::log1p(-pi2);
  const double sd_prior = std::sqrt(s2);
  arma::vec lbf(m), lA(m);
  for (arma::uword j = 0; j < p; ++j) {
    const double c = S_xx(j, j);
    const double v = s2 / (1.0 + c * s2);   // posterior variance of an included b_jl
    arma::rowvec r = S_xg.row(j) - S_xx.row(j) * B + c * B.row(j);
    double LA = 0.0;
    for (arma::uword l = 0; l < m; ++l) {
      lbf(l) = -0.5 * std::log1p(c * s2) + 0.5 * r(l) * r(l) * v;
      lA(l) = log_add_exp(l1mpi2, lpi2 + lbf(l));
      LA += lA(l);
    }
    // P(I_j = 1 | rest)
    const double log_on = lpi1 + LA, log_den = log_add_exp(log_on, l1mpi1);
    const double L0 = m * l1mpi2;           // log P(all U = 0 | I = 1, data) * A_j
    const double gap = L0 - LA;             // <= 0
    pip_rb(j) = gap >= 0.0 ? 0.0 : std::exp(log_on - log_den + std::log1p(-std::exp(gap)));
    I_beta(j) = R::unif_rand() < std::exp(log_on - log_den) ? 1.0 : 0.0;
    for (arma::uword l = 0; l < m; ++l) {
      const double pu = I_beta(j) == 1.0 ? std::exp(lpi2 + lbf(l) - lA(l)) : pi2;
      U_beta(j, l) = R::unif_rand() < pu ? 1.0 : 0.0;
      if (I_beta(j) == 1.0 && U_beta(j, l) == 1.0) {
        b(j, l) = v * r(l) + std::sqrt(v) * R::norm_rand();
      } else {
        b(j, l) = sd_prior * R::norm_rand();
      }
    }
    B.row(j) = I_beta(j) * (U_beta.row(j) % b.row(j));
  }
  return List::create(_["b"] = b, _["I_beta"] = I_beta, _["U_beta"] = U_beta, _["B"] = B,
                      _["pip_rb"] = pip_rb);
}

//' Negative-binomial dispersion r_k via the Chinese restaurant table augmentation
//'
//' L = sum_i sum_{t=1}^{y_i} Bern(r / (r + t - 1)),
//' r | L, theta ~ Ga(c1 + L, c2 + sum_i log(1 + exp(theta_i))).
//' The Bernoulli probability depends on t only, so the draws at level t add up
//' to Bin(N_t, r / (r + t - 1)) with N_t = #{i : y_i >= t}. L is drawn as one
//' binomial per count level (max(y) draws) instead of one Bernoulli per unit
//' of count (sum(y) draws); the distribution of L is the same.
//' @noRd
// [[Rcpp::export]]
double update_r_cpp(const arma::vec& y, const arma::vec& theta, double r,
                    double c1, double c2) {
  const arma::uword n = y.n_elem;
  int ymax = 0;
  for (arma::uword i = 0; i < n; ++i) ymax = std::max(ymax, static_cast<int>(y(i)));
  std::vector<double> Nt(ymax + 1, 0.0);     // first: #{y_i = t}
  for (arma::uword i = 0; i < n; ++i) Nt[static_cast<int>(y(i))] += 1.0;
  for (int t = ymax - 1; t >= 1; --t) Nt[t] += Nt[t + 1];  // then: #{y_i >= t}
  double L = 0.0, rate = c2;
  // r / (r + (t - 1)): written so that t = 1 gives exactly 1 ((r + 1) - 1 can
  // round below r, and a probability above 1 makes rbinom return NaN)
  for (int t = 1; t <= ymax; ++t) L += R::rbinom(Nt[t], r / (r + (t - 1)));
  for (arma::uword i = 0; i < n; ++i) rate += softplus(theta(i));
  return R::rgamma(c1 + L, 1.0 / rate);
}

//' Joint move of (r_k, mu_k) along the ridge mu_k + log r_k = const
//'
//' The mean of a negative binomial count is r exp(theta), so the data identify
//' delta = mu_k + log r_k much better than r_k itself and the conditionals
//' r | mu and mu | r move along that ridge in very small steps. This kernel
//' holds delta fixed and draws l = log r from
//'   p(l | delta, eta, y) propto Ga(e^l; c1, c2) e^l N(delta - l; 0, mu_var)
//'                               prod_i NB(y_i | e^l, sigma(delta - l + eta_i)),
//' with psi integrated out (as in the CRT update), by one stepping-out /
//' shrinkage slice-sampling update (Neal, 2003). `eta` is theta minus mu_k.
//' The (r, mu) -> (l, delta) Jacobian is e^l. The width `w` affects only the
//' number of density evaluations, not the invariant distribution.
//' Returns (r, mu).
//' @noRd
// [[Rcpp::export]]
NumericVector update_r_ridge_cpp(const arma::vec& y, const arma::vec& eta,
                                 double r, double mu, double c1, double c2,
                                 double mu_var, double w = 0.5, int max_steps = 50) {
  const arma::uword n = y.n_elem;
  int ymax = 0;
  double sy = 0.0;
  for (arma::uword i = 0; i < n; ++i) {
    ymax = std::max(ymax, static_cast<int>(y(i)));
    sy += y(i);
  }
  std::vector<double> cnt(ymax + 1, 0.0);
  for (arma::uword i = 0; i < n; ++i) cnt[static_cast<int>(y(i))] += 1.0;
  const double delta = mu + std::log(r);
  // log density of l = log r given delta, up to a constant
  auto lp = [&](double l) {
    const double rr = std::exp(l), m0 = delta - l;
    double a = -static_cast<double>(n) * R::lgammafn(rr);
    for (int u = 0; u <= ymax; ++u)
      if (cnt[u] > 0.0) a += cnt[u] * R::lgammafn(u + rr);
    double sp = 0.0;
    for (arma::uword i = 0; i < n; ++i) sp += (y(i) + rr) * softplus(m0 + eta(i));
    return a + sy * m0 - sp + c1 * l - c2 * rr - 0.5 * m0 * m0 / mu_var;
  };
  const double x0 = std::log(r);
  const double ly = lp(x0) - R::exp_rand();
  double lo = x0 - w * R::unif_rand();
  double hi = lo + w;
  for (int j = 0; j < max_steps && lp(lo) > ly; ++j) lo -= w;
  for (int j = 0; j < max_steps && lp(hi) > ly; ++j) hi += w;
  double x1 = x0;
  for (int j = 0; j < 200; ++j) {
    x1 = lo + (hi - lo) * R::unif_rand();
    if (lp(x1) > ly) break;
    if (x1 < x0) lo = x1; else hi = x1;
    if (j == 199) x1 = x0;  // numerically degenerate slice: stay
  }
  return NumericVector::create(std::exp(x1), delta - x1);
}

//' Joint update of the cis-SNP weights gamma (Eq. 1) for every gene
//'
//' SNP columns are ordered by gene; gene j owns columns gstart(j) to gend(j).
//' Reference panel likelihood: x_j = Z^R_j gamma_j + e,  e ~ N(0, sigma2_j I),
//' sigma2_j ~ IG(a_sig, b_sig) (a_sig = b_sig = 0 gives the Jeffreys prior),
//' gamma_d ~ I_d N(0, sigma2_j upsilon2_j), I_d ~ Ber(pi_j), pi_j ~ Beta(a_pi, b_pi).
//' GWAS (feedback) likelihood: G - X_hat_{-j} B_{-j} = Z^G_j gamma_j beta_j' + E,
//' rows of E ~ N(0, W^{-1}). Pass B = 0 for a reference-only (two-stage) fit.
//' Each SNP gets a blocked (I_d, gamma_d) draw with gamma_d integrated out of
//' the indicator step, followed by a joint refresh of the active set.
//' @noRd
// [[Rcpp::export]]
List update_gamma_block_cpp(const arma::mat& ZRtZR, const arma::vec& ZRtx,
                            const arma::vec& xtx, const arma::mat& ZGtZG,
                            const arma::mat& ZGtG, const arma::mat& B,
                            const arma::mat& W, const IntegerVector& gstart,
                            const IntegerVector& gend, arma::vec gamma,
                            arma::vec I_gamma, arma::vec sigma2, arma::vec upsilon2,
                            arma::vec pi_gamma, double n1, double a_ups,
                            double b_ups, double a_sig, double b_sig,
                            double a_pi, double b_pi, bool refresh) {
  const arma::uword p = B.n_rows, G = gamma.n_elem;
  // Mv-type bookkeeping: M = Gamma B (G x m); we need ZGtZG (M v) for v = W beta_j.
  arma::mat M(G, B.n_cols, arma::fill::zeros);
  for (arma::uword j = 0; j < p; ++j)
    for (int d = gstart[j]; d <= gend[j]; ++d) M.row(d) = gamma(d) * B.row(j);

  for (arma::uword j = 0; j < p; ++j) {
    const arma::uword s0 = gstart[j], s1 = gend[j];
    const arma::uvec S = arma::regspace<arma::uvec>(s0, s1);
    const arma::vec beta = B.row(j).t();
    const arma::vec v = W * beta;
    const double w = arma::dot(beta, v);
    const double s2 = sigma2(j);
    arma::vec gj = gamma.subvec(s0, s1);
    // GWAS linear term pieces, valid for all SNPs of gene j:
    //   hG_d = ZGtG[d,] v - ZGtZG[d,] (M v) + ZGtZG_dd gamma_d w
    arma::vec ZGtGv = ZGtG.rows(S) * v;
    arma::vec Mv = M * v;
    arma::vec t = ZGtZG.rows(S) * Mv;  // only rows of gene j are needed
    const arma::mat RR = ZRtZR.submat(S, S);
    const arma::mat GG = ZGtZG.submat(S, S);

    double vv = s2 * upsilon2(j);
    const double lpi = logit(std::min(std::max(pi_gamma(j), 1e-10), 1 - 1e-10));
    for (arma::uword a = 0; a < S.n_elem; ++a) {
      const arma::uword d = s0 + a;
      double ad = RR(a, a) / s2 + w * GG(a, a);
      double hR = (ZRtx(d) - arma::dot(RR.row(a), gj) + RR(a, a) * gj(a)) / s2;
      double hG = ZGtGv(a) - t(a) + GG(a, a) * gj(a) * w;
      double h = hR + hG;
      double prec = ad + 1.0 / vv;
      double logbf = -0.5 * std::log1p(ad * vv) + 0.5 * h * h / prec;
      int Id = rbern_logit(lpi + logbf);
      double gnew = Id ? h / prec + R::norm_rand() / std::sqrt(prec) : 0.0;
      double delta = gnew - gj(a);
      if (delta != 0.0) {
        // M row d changes by delta * beta' -> (M v)_d changes by delta * w
        t += GG.col(a) * (delta * w);
        gj(a) = gnew;
      }
      I_gamma(d) = Id;
    }

    if (refresh) {
      arma::uvec A = arma::find(I_gamma.subvec(s0, s1) > 0.5);
      if (A.n_elem > 0) {
        // hG_A without gene j's own contribution: ZGtGv - (t - GG gj w)
        arma::vec hGfull = ZGtGv - t + GG * gj * w;
        arma::mat P = RR.submat(A, A) / s2 + w * GG.submat(A, A);
        P.diag() += 1.0 / vv;
        arma::vec ZRtx_j = ZRtx.subvec(s0, s1);
        arma::vec h = ZRtx_j.elem(A) / s2 + hGfull.elem(A);
        arma::vec gA = rmvn_canonical(P, h);
        arma::vec gnew = arma::zeros<arma::vec>(S.n_elem);
        gnew.elem(A) = gA;
        t += GG * ((gnew - gj) * w);
        gj = gnew;
      }
    }

    gamma.subvec(s0, s1) = gj;
    for (arma::uword a = 0; a < S.n_elem; ++a) M.row(s0 + a) = gj(a) * B.row(j);

    // sigma2_j, upsilon2_j, pi_gamma_j
    const double nA = arma::accu(I_gamma.subvec(s0, s1));
    const double gg = arma::dot(gj, gj);
    double rss = xtx(j) - 2.0 * arma::dot(gj, ZRtx.subvec(s0, s1)) + arma::as_scalar(gj.t() * RR * gj);
    rss = std::max(rss, 1e-10);
    sigma2(j) = 1.0 / R::rgamma(a_sig + 0.5 * (n1 + nA), 1.0 / (b_sig + 0.5 * (rss + gg / upsilon2(j))));
    upsilon2(j) = 1.0 / R::rgamma(a_ups + 0.5 * nA, 1.0 / (b_ups + 0.5 * gg / sigma2(j)));
    pi_gamma(j) = R::rbeta(a_pi + nA, b_pi + S.n_elem - nA);
  }
  return List::create(_["gamma"] = gamma, _["I_gamma"] = I_gamma,
                      _["sigma2"] = sigma2, _["upsilon2"] = upsilon2,
                      _["pi_gamma"] = pi_gamma);
}

//' Polya-Gamma PG(f, z) draw for fractional shape 0 < f < 1
//'
//' Uses the series representation PG(f, z) = (1 / 2 pi^2) sum_k g_k /
//' ((k - 1/2)^2 + z^2 / (4 pi^2)), g_k ~ Ga(f, 1), keeping the first K terms
//' exactly and replacing the remainder by its expectation (computed from the
//' closed-form mean f tanh(z/2) / (2z)). The remainder has variance
//' O(f / K^3), negligible for K = 20.
//' @noRd
// [[Rcpp::export]]
arma::vec rpg_frac_cpp(const arma::vec& f, const arma::vec& z, int K = 20) {
  const double pi2 = M_PI * M_PI;
  arma::vec out(f.n_elem, arma::fill::zeros);
  for (arma::uword i = 0; i < f.n_elem; ++i) {
    if (f(i) <= 0) continue;
    const double c = z(i) * z(i) / (4.0 * pi2);
    double draw = 0.0, partial_mean = 0.0;
    for (int k = 1; k <= K; ++k) {
      const double den = (k - 0.5) * (k - 0.5) + c;
      draw += R::rgamma(f(i), 1.0) / den;
      partial_mean += f(i) / den;
    }
    const double az = std::fabs(z(i));
    const double full_mean = az < 1e-8 ? f(i) / 4.0 : f(i) * std::tanh(az / 2.0) / (2.0 * az);
    out(i) = draw / (2.0 * pi2) + std::max(full_mean - partial_mean / (2.0 * pi2), 0.0);
  }
  return out;
}

//' Polya-Gamma PG(h, z) draw for any shape h > 0 (truncated series, matched remainder)
//'
//' PG(h, z) = (1 / 2 pi^2) sum_k g_k / d_k, g_k ~ Ga(h, 1),
//' d_k = (k - 1/2)^2 + z^2 / (4 pi^2). The first K terms are drawn exactly.
//' The remainder sum_{k > K} is replaced by a gamma variable with the
//' remainder's exact mean and variance, obtained by subtracting the partial
//' sums from the closed forms
//'   E PG(1, z) = tanh(z/2) / (2z),
//'   Var PG(1, z) = (sinh z - z) / (4 z^3 cosh^2(z/2))
//'                = (t - z (1 - t^2) / 2) / (2 z^3),  t = tanh(z/2)
//' (the second form does not overflow; a Taylor series is used for |z| < 0.05).
//' The draw therefore has the exact mean and variance of PG(h, z) for every K.
//' With K = 4 the remainder carries about 3e-4 of the variance at z = 0. Cost:
//' K + 1 gamma draws at any shape.
//' @noRd
// [[Rcpp::export]]
arma::vec rpg_series_cpp(const arma::vec& h, const arma::vec& z, int K = 4) {
  const double pi2 = M_PI * M_PI, c1 = 1.0 / (2.0 * pi2), c2 = c1 * c1;
  arma::vec out(h.n_elem, arma::fill::zeros);
  for (arma::uword i = 0; i < h.n_elem; ++i) {
    const double hh = h(i);
    if (!(hh > 0.0)) continue;
    const double az = std::fabs(z(i)), z2 = az * az, c = z2 / (4.0 * pi2);
    double draw = 0.0, s1 = 0.0, s2 = 0.0;
    for (int k = 1; k <= K; ++k) {
      const double inv = 1.0 / ((k - 0.5) * (k - 0.5) + c);
      draw += R::rgamma(hh, 1.0) * inv;
      s1 += inv;
      s2 += inv * inv;
    }
    double m1, v1;  // mean and variance of PG(1, z)
    if (az < 0.05) {
      m1 = 0.25 - z2 / 48.0 + z2 * z2 / 480.0;
      v1 = 1.0 / 24.0 - z2 / 120.0 + 17.0 * z2 * z2 / 13440.0;
    } else {
      const double t = std::tanh(0.5 * az);
      m1 = t / (2.0 * az);
      v1 = (t - 0.5 * az * (1.0 - t * t)) / (2.0 * az * z2);
    }
    const double mR = hh * (m1 - c1 * s1), vR = hh * (v1 - c2 * s2);
    double rem = mR > 0.0 ? mR : 0.0;
    if (mR > 0.0 && vR > 0.0) rem = R::rgamma(mR * mR / vR, vR / mR);
    out(i) = c1 * draw + rem;
  }
  return out;
}
