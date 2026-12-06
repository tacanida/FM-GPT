// Kernels for the variational Bayes fit (fmgptvb). Separate from the Gibbs
// sampler kernels in fmgpt_kernels.cpp; no random numbers are used here.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

// q(F_i) = N(V_i h_i, V_i) for every individual i, with precision
// V_i^{-1} = I_m + sum_k W_ik E[lambda_k lambda_k'].
//
// M  n x m(m+1)/2: row i holds sum_k W_ik E[lambda_k lambda_k'] packed by
//    columns of the upper triangle, (1,1), (1,2), (2,2), (1,3), ...
// H  n x m: the linear terms h_i.
// Returns EF (n x m), VFpack (n x m(m+1)/2, same packing) and the sum over i
// of log det V_i.
// [[Rcpp::export]]
List vb_F_kernel(const arma::mat& M, const arma::mat& H) {
  const arma::uword n = H.n_rows, m = H.n_cols;
  const arma::uword np = m * (m + 1) / 2;
  if (M.n_rows != n || M.n_cols != np) stop("vb_F_kernel: M has the wrong dimensions");
  arma::mat EF(n, m), VFpack(n, np);
  std::vector<double> P(m * m), L(m * m), Li(m * m), V(m * m);
  double logdet = 0.0;
  for (arma::uword i = 0; i < n; ++i) {
    arma::uword idx = 0;
    for (arma::uword b = 0; b < m; ++b) {
      for (arma::uword a = 0; a <= b; ++a, ++idx) {
        double v = M(i, idx) + (a == b ? 1.0 : 0.0);
        P[a + m * b] = v;
        P[b + m * a] = v;
      }
    }
    // P = L L' (L lower triangular)
    for (arma::uword j = 0; j < m; ++j) {
      double d = P[j + m * j];
      for (arma::uword k = 0; k < j; ++k) d -= L[j + m * k] * L[j + m * k];
      if (!(d > 0.0)) stop("vb_F_kernel: precision of q(F_i) is not positive definite");
      d = std::sqrt(d);
      L[j + m * j] = d;
      logdet -= 2.0 * std::log(d);
      for (arma::uword r = j + 1; r < m; ++r) {
        double s = P[r + m * j];
        for (arma::uword k = 0; k < j; ++k) s -= L[r + m * k] * L[j + m * k];
        L[r + m * j] = s / d;
      }
    }
    // Li = L^{-1} (lower triangular)
    for (arma::uword j = 0; j < m; ++j) {
      Li[j + m * j] = 1.0 / L[j + m * j];
      for (arma::uword r = j + 1; r < m; ++r) {
        double s = 0.0;
        for (arma::uword k = j; k < r; ++k) s -= L[r + m * k] * Li[k + m * j];
        Li[r + m * j] = s / L[r + m * r];
      }
    }
    // V = Li' Li
    for (arma::uword b = 0; b < m; ++b) {
      for (arma::uword a = 0; a <= b; ++a) {
        double s = 0.0;
        for (arma::uword k = b; k < m; ++k) s += Li[k + m * a] * Li[k + m * b];
        V[a + m * b] = s;
        V[b + m * a] = s;
      }
    }
    for (arma::uword a = 0; a < m; ++a) {
      double s = 0.0;
      for (arma::uword b = 0; b < m; ++b) s += V[a + m * b] * H(i, b);
      EF(i, a) = s;
    }
    idx = 0;
    for (arma::uword b = 0; b < m; ++b) {
      for (arma::uword a = 0; a <= b; ++a, ++idx) VFpack(i, idx) = V[a + m * b];
    }
  }
  return List::create(Named("EF") = EF, Named("VFpack") = VFpack, Named("logdet") = logdet);
}

// ---- theta moments and q(t_k) ------------------------------------------------
// t_k = (mu_k, alpha_k, lambda_k) (K = ne + m), ED = [Dfix, E[F]] (n x K),
// the factor block of t_k at positions ne, ..., K - 1, VFpack as in vb_F_kernel.

// E[theta_ik] and E[theta_ik^2] for all i, k.
// [[Rcpp::export]]
List vb_theta_moments_cpp(const arma::mat& ED, const arma::mat& th_m, const arma::cube& th_V,
                          const arma::mat& VFpack, int ne) {
  const arma::uword n = ED.n_rows, K = ED.n_cols, q = th_m.n_rows, m = K - ne;
  arma::mat Eth = ED * th_m.t(), Eth2(n, q);
  arma::vec Lp(VFpack.n_cols);
  for (arma::uword k = 0; k < q; ++k) {
    arma::mat Ett = th_V.slice(k) + th_m.row(k).t() * th_m.row(k);
    arma::uword idx = 0;
    for (arma::uword b = 0; b < m; ++b)
      for (arma::uword a = 0; a <= b; ++a, ++idx)
        Lp(idx) = Ett(ne + a, ne + b) * (a == b ? 1.0 : 2.0);
    Eth2.col(k) = arma::sum((ED * Ett) % ED, 1) + VFpack * Lp;
  }
  return List::create(Named("Eth") = Eth, Named("Eth2") = Eth2);
}

// q(t_k) = N(V_k ED' WY_k, V_k), V_k^{-1} = ED' diag(W_k) ED + (sum_i W_ik V_F,i in
// the factor block) + diag(prior_prec_k).
// [[Rcpp::export]]
List vb_theta_update_cpp(const arma::mat& ED, const arma::mat& W, const arma::mat& WY,
                         const arma::mat& VFpack, int ne, const arma::mat& prior_prec) {
  const arma::uword K = ED.n_cols, q = W.n_cols, m = K - ne;
  arma::mat th_m(q, K);
  arma::cube th_V(K, K, q);
  arma::mat P(K, K), R(K, K);
  for (arma::uword k = 0; k < q; ++k) {
    const arma::vec w = W.col(k);
    P = ED.t() * (ED.each_col() % w);
    arma::rowvec s = w.t() * VFpack;
    arma::uword idx = 0;
    for (arma::uword b = 0; b < m; ++b)
      for (arma::uword a = 0; a <= b; ++a, ++idx) {
        P(ne + a, ne + b) += s(idx);
        if (a != b) P(ne + b, ne + a) += s(idx);
      }
    P.diag() += prior_prec.row(k).t();
    P = arma::symmatu(P);
    if (!arma::chol(R, P)) stop("vb_theta_update_cpp: precision of q(t_k) is not positive definite");
    arma::mat Ri = arma::inv(arma::trimatu(R));
    arma::mat V = Ri * Ri.t();
    th_V.slice(k) = V;
    th_m.row(k) = (V * (ED.t() * WY.col(k))).t();
  }
  return List::create(Named("th_m") = th_m, Named("th_V") = th_V);
}

// ---- one-dimensional maximization (r_k and the (r_k, mu_k) ridge) --------------

// Brent's minimizer as in R's optimize() (Brent_fmin in R's src/library/stats/src/optimize.c).
template <typename F>
static double vb_brent_fmin(double ax, double bx, F f, double tol) {
  const double c = (3. - std::sqrt(5.)) * .5;
  double a = ax, b = bx, d = 0., e = 0., p, q, r, u, v, w, x, t2, fu, fv, fw, fx, xm, tol1, tol3;
  double eps = std::sqrt(DBL_EPSILON);
  v = a + c * (b - a);
  w = v;
  x = v;
  fx = f(x);
  fv = fx;
  fw = fx;
  tol3 = tol / 3.;
  for (;;) {
    xm = (a + b) * .5;
    tol1 = eps * std::fabs(x) + tol3;
    t2 = tol1 * 2.;
    if (std::fabs(x - xm) <= t2 - (b - a) * .5) break;
    p = 0.;
    q = 0.;
    r = 0.;
    if (std::fabs(e) > tol1) {
      r = (x - w) * (fx - fv);
      q = (x - v) * (fx - fw);
      p = (x - v) * q - (x - w) * r;
      q = (q - r) * 2.;
      if (q > 0.) p = -p; else q = -q;
      r = e;
      e = d;
    }
    if (std::fabs(p) >= std::fabs(q * .5 * r) || p <= q * (a - x) || p >= q * (b - x)) {
      if (x < xm) e = b - x; else e = a - x;
      d = c * e;
    } else {
      d = p / q;
      u = x + d;
      if (u - a < t2 || b - u < t2) {
        d = tol1;
        if (x >= xm) d = -d;
      }
    }
    if (std::fabs(d) >= tol1) u = x + d;
    else if (d > 0.) u = x + tol1;
    else u = x - tol1;
    fu = f(u);
    if (fu <= fx) {
      if (u < x) b = x; else a = x;
      v = w; w = x; x = u;
      fv = fw; fw = fx; fx = fu;
    } else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x) {
        v = w; fv = fw;
        w = u; fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u; fv = fu;
      }
    }
  }
  return x;
}

// S(r) = sum_i [lgamma(y_i + r) - lgamma(r)] of a count trait and its first two
// derivatives in log r. Two equivalent forms, chosen in R (vb_data()):
//   table:  S = sum_t N_t log(r + t), N_t = #{i: y_i > t}, t = 0, ..., max(y) - 1;
//   values: S = sum_u c_u [lgamma(u + r) - lgamma(r)] over the distinct positive
//           values u with counts c_u (cheaper when max(y) is large).
struct VbCountSum {
  bool table;
  arma::vec N, t, u, c;
  explicit VbCountSum(const List& ct) {
    table = as<bool>(ct["use_table"]);
    if (table) {
      N = as<arma::vec>(ct["N"]);
      t = as<arma::vec>(ct["t"]);
    } else {
      u = as<arma::vec>(ct["u"]);
      c = as<arma::vec>(ct["c"]);
    }
  }
  double value(double r) const {
    double s = 0.0;
    if (table) {
      for (arma::uword j = 0; j < N.n_elem; ++j) s += N(j) * std::log(r + t(j));
    } else {
      const double lg = R::lgammafn(r);
      for (arma::uword j = 0; j < u.n_elem; ++j) s += c(j) * (R::lgammafn(u(j) + r) - lg);
    }
    return s;
  }
  void derivs(double r, double& d1, double& d2) const {
    d1 = 0.0;
    d2 = 0.0;
    if (table) {
      for (arma::uword j = 0; j < N.n_elem; ++j) {
        double v = r / (r + t(j));
        d1 += N(j) * v;
        d2 += N(j) * v * t(j) / (r + t(j));
      }
    } else {
      const double dg = R::digamma(r), tg = R::trigamma(r);
      double s1 = 0.0, s2 = 0.0;
      for (arma::uword j = 0; j < u.n_elem; ++j) {
        s1 += c(j) * (R::digamma(u(j) + r) - dg);
        s2 += c(j) * (R::trigamma(u(j) + r) - tg);
      }
      d1 = r * s1;
      d2 = d1 + r * r * s2;
    }
  }
};

// [[Rcpp::export]]
double vb_count_sum_cpp(const List& ct, double r) { return VbCountSum(ct).value(r); }

// Maximize a smooth f on [lo, hi] from x0: Newton steps with backtracking
// while f'' < 0, Brent over [lo, hi] if Newton stalls. The result never has a
// lower f than x0. fd(x, g, h) returns f and sets g = f', h = f''.
template <typename FD>
static double vb_maximize_1d(FD fd, double x0, double lo, double hi) {
  double g, h;
  double x = std::min(std::max(x0, lo), hi);
  double fx = fd(x, g, h);
  const double f0 = fx;
  bool ok = false;
  for (int it = 0; it < 100; ++it) {
    if (!(h < 0.0) || !std::isfinite(g)) break;
    double step = -g / h;
    if (std::fabs(step) < 1e-10 * (1.0 + std::fabs(x))) {
      ok = true;
      break;
    }
    double xn = std::min(std::max(x + step, lo), hi), gn, hn, fn = fd(xn, gn, hn);
    int bt = 0;
    while (!(fn >= fx) && bt < 50) {
      xn = x + 0.5 * (xn - x);
      fn = fd(xn, gn, hn);
      ++bt;
    }
    if (!(fn >= fx)) break;
    bool small = std::fabs(xn - x) < 1e-12 * (1.0 + std::fabs(x));
    x = xn;
    fx = fn;
    g = gn;
    h = hn;
    if (small) {
      ok = true;
      break;
    }
  }
  if (!ok) {
    double dg, dh;
    double xb = vb_brent_fmin(lo, hi, [&](double z) { return -fd(z, dg, dh); }, 1e-10);
    double fb = fd(xb, dg, dh);
    if (fb > fx) {
      x = xb;
      fx = fb;
    }
  }
  return fx >= f0 ? x : x0;
}

// r_k update: maximize over log r in [lo, hi], from log r0, with S(r) of VbCountSum,
// S(r) - r lin + (a - 1) log r - b r.
// [[Rcpp::export]]
double vb_r_update_cpp(const List& ct, double lin, double a, double b, double r0, double lo,
                       double hi) {
  const VbCountSum cs(ct);
  auto fd = [&](double lr, double& g, double& h) {
    double r = std::exp(lr), d1, d2;
    cs.derivs(r, d1, d2);
    g = d1 - r * (lin + b) + (a - 1.0);
    h = d2 - r * (lin + b);
    return cs.value(r) - r * lin + (a - 1.0) * lr - b * r;
  };
  return std::exp(vb_maximize_1d(fd, std::log(r0), lo, hi));
}

// Ridge move of (log r_k, mu_k): the objective of vb_ridge_r_mu() as a function
// of the shift s (r = r0 e^s, mu = m0 - s), from its precomputed sums.
// Returns c(s_max, f(s_max) - f(0)).
// [[Rcpp::export]]
arma::vec vb_ridge_cpp(const List& ct, double r0, double m0, double n,
                       double sy, double s_yl2c, double s_l2c, double s_ye1, double s_e1,
                       const arma::vec& q_y, const arma::vec& q_1, double a, double b,
                       double mu_var, double lo, double hi) {
  const VbCountSum cs(ct);
  auto fd = [&](double s, double& g, double& h) {
    double r = r0 * std::exp(s), d1, d2;
    cs.derivs(r, d1, d2);
    double qy = q_y(0) - 2.0 * s * q_y(1) + s * s * q_y(2);
    double q1 = q_1(0) - 2.0 * s * q_1(1) + s * s * q_1(2);
    double dqy = -2.0 * q_y(1) + 2.0 * s * q_y(2);
    double dq1 = -2.0 * q_1(1) + 2.0 * s * q_1(2);
    double c1 = s_e1 - s * n;  // r * c1 term
    g = d1 - r * s_l2c - 0.5 * sy - 0.5 * r * (c1 - n) - 0.5 * dqy -
      0.5 * r * (q1 + dq1) + (a - 1.0) - b * r + (m0 - s) / mu_var;
    h = d2 - r * s_l2c - 0.5 * r * (c1 - 2.0 * n) - q_y(2) -
      0.5 * r * (q1 + 2.0 * dq1 + 2.0 * q_1(2)) - b * r - 1.0 / mu_var;
    return cs.value(r) - s_yl2c - r * s_l2c +
      0.5 * (s_ye1 - s * sy - r * c1) - 0.5 * (qy + r * q1) +
      (a - 1.0) * std::log(r) - b * r - (m0 - s) * (m0 - s) / (2.0 * mu_var);
  };
  double g, h;
  double smax = vb_maximize_1d(fd, 0.0, lo, hi);
  arma::vec out(2);
  out(0) = smax;
  out(1) = fd(smax, g, h) - fd(0.0, g, h);
  return out;
}
