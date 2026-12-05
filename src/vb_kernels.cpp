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
  arma::mat P(m, m), R(m, m), Ri(m, m), V(m, m);
  double logdet = 0.0;
  for (arma::uword i = 0; i < n; ++i) {
    arma::uword idx = 0;
    for (arma::uword b = 0; b < m; ++b) {
      for (arma::uword a = 0; a <= b; ++a, ++idx) {
        double v = M(i, idx) + (a == b ? 1.0 : 0.0);
        P(a, b) = v;
        P(b, a) = v;
      }
    }
    if (!arma::chol(R, P)) stop("vb_F_kernel: precision of q(F_i) is not positive definite");
    Ri = arma::inv(arma::trimatu(R));
    V = Ri * Ri.t();
    EF.row(i) = (V * H.row(i).t()).t();
    logdet -= 2.0 * arma::accu(arma::log(R.diag()));
    idx = 0;
    for (arma::uword b = 0; b < m; ++b) {
      for (arma::uword a = 0; a <= b; ++a, ++idx) VFpack(i, idx) = V(a, b);
    }
  }
  return List::create(Named("EF") = EF, Named("VFpack") = VFpack, Named("logdet") = logdet);
}
