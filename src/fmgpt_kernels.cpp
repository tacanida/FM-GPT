// FM-GPT Gibbs sampler kernels.
//
// Notation follows Canida et al. (2026) and docs/derivations.md:
//   Y_tilde  augmented response (n2 x q),  psi  Polya-Gamma / precision weights (n2 x q)
//   Lambda   loadings (q x m),  F  factor scores (n2 x m)
//   X_hat    GReX (n2 x p),  B = b o (I_beta 1' o U_beta)  gene effects (p x m)
//   Omega    factor residual covariance (m x m), W = Omega^{-1}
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
//' @noRd
// [[Rcpp::export]]
arma::mat update_F_cpp(const arma::mat& E, const arma::mat& psi,
                       const arma::mat& Lambda, const arma::mat& prior_mean,
                       const arma::mat& W, bool shared_psi) {
  const arma::uword n = E.n_rows, m = Lambda.n_cols;
  arma::mat F(n, m);
  arma::mat L, Lt;
  if (shared_psi) {
    arma::mat P = Lambda.t() * (Lambda.each_col() % psi.row(0).t()) + W;
    if (!arma::chol(L, P, "lower")) Rcpp::stop("F precision not positive definite");
    Lt = L.t();
    arma::mat H = (E.each_row() % psi.row(0)) * Lambda + prior_mean * W;  // n x m
    arma::mat Mu = arma::solve(arma::trimatu(Lt), arma::solve(arma::trimatl(L), H.t()));
    arma::mat Z(m, n);
    for (arma::uword i = 0; i < n; ++i) Z.col(i) = rnorm_vec(m);
    F = (Mu + arma::solve(arma::trimatu(Lt), Z)).t();
    return F;
  }
  for (arma::uword i = 0; i < n; ++i) {
    arma::rowvec ps = psi.row(i);
    arma::mat P = Lambda.t() * (Lambda.each_col() % ps.t()) + W;
    arma::vec h = Lambda.t() * (ps % E.row(i)).t() + W * prior_mean.row(i).t();
    F.row(i) = rmvn_canonical(P, h).t();
  }
  return F;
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

//' Sequential update of (b_j, I_j, U_j.) for every gene (Eq. 2)
//'
//' Uses only the sufficient statistics S_xx = X_hat' X_hat and
//' S_xg = X_hat' G, where G = F - C alpha (factor-level covariates) or F.
//' For gene j with residual cross-product r_j = X_hat_j'(G - X_hat_{-j} B_{-j}),
//' c_j = X_hat_j' X_hat_j and D_j = diag(I_j U_j.):
//'   b_j | rest ~ N(P^{-1} D W r_j, P^{-1}),  P = c_j D W D + W / s2   (exact for any Omega)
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

//' Negative-binomial dispersion r_k via the Chinese restaurant table augmentation
//'
//' l_i = sum_{t=1}^{y_i} Bern(r / (r + t - 1)),
//' r | rest ~ Ga(c1 + sum l_i, c2 + sum log(1 + exp(theta_i))).
//' @noRd
// [[Rcpp::export]]
double update_r_cpp(const arma::vec& y, const arma::vec& theta, double r,
                    double c1, double c2) {
  double L = 0.0, rate = c2;
  for (arma::uword i = 0; i < y.n_elem; ++i) {
    const int yi = static_cast<int>(y(i));
    for (int t = 1; t <= yi; ++t) {
      if (R::unif_rand() < r / (r + t - 1.0)) L += 1.0;
    }
    rate += softplus(theta(i));
  }
  return R::rgamma(c1 + L, 1.0 / rate);
}

//' Joint update of the cis-SNP weights gamma (Eq. 1) for every gene
//'
//' SNP columns are ordered by gene; gene j owns columns gstart(j) to gend(j).
//' Reference panel likelihood: x_j = Z^R_j gamma_j + e,  e ~ N(0, sigma2_j I),
//' sigma2_j ~ IG(a_sig, b_sig) (a_sig = b_sig = 0 gives the Jeffreys prior),
//' gamma_d ~ I_d N(0, sigma2_j upsilon2_j), I_d ~ Ber(pi_j), pi_j ~ Beta(a_pi, b_pi).
//' GWAS (feedback) likelihood: G - X_hat_{-j} B_{-j} = Z^G_j gamma_j beta_j' + E,
//' rows of E ~ N(0, Omega). Pass B = 0 for a reference-only (two-stage) fit.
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
