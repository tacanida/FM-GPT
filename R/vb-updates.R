# Variational Bayes (CAVI) for FM-GPT: coordinate updates and the evidence
# lower bound (ELBO). The model is that of fmgpt() with the MGP loading prior;
# see plans/vb-plan.md for the variational family.
#
# Phenotype k, individual i, linear predictor
#   theta_ik = mu_k [+ c_i' alpha_k (trait-level covariates)] + lambda_k' F_i,
# with design D_i = (1, [c_i], F_i) and coefficients t_k = (mu_k, [alpha_k], lambda_k).
# Continuous traits: y_ik ~ N(theta_ik, 1/psi_k). Binary and count traits use
# the Polya-Gamma bound (Polson, Scott and Windle 2013; Durante and Rigon 2019):
#   p(y | theta) = c(y) exp(kappa theta) / (1 + e^theta)^xi,
#   xi = 1, kappa = y - 1/2 (binary);  xi = y + r_k, kappa = (y - r_k)/2 (count),
# with q(omega_ik) = PG(xi_ik, c_ik), c_ik = sqrt(E[theta_ik^2]),
# E[omega_ik] = xi_ik tanh(c_ik/2) / (2 c_ik). Both cases give Gaussian
# pseudo-likelihoods with weights W_ik (E[psi_k] or E[omega_ik]) and linear
# terms WY_ik (E[psi_k] y_ik or kappa_ik).
#
# Variational state `vs` (one grid point of (pi1, pi2)):
#   EF (n x m), VFpack (n x m(m+1)/2), logdetVF
#                                   q(F_i) = N(EF[i, ], V_i), V_i packed by rows
#   th_m (q x K), th_V (K, K, q)    q(t_k) = N(th_m[k, ], th_V[, , k]), K = 1 + dt + m
#   psi_a, psi_b (q)                q(psi_k) = Ga(psi_a, psi_b), continuous traits
#   pgc (n x q)                     PG tilting parameters c_ik, discrete traits
#   r (q)                           NB dispersion, point estimate (count traits)
#   al_m (d x m), al_V (d x d)      factor-level covariate effects: q(alpha_.l) = N(al_m[, l], al_V)
#   phi_a (q), phi_b (q x m)        q(phi_kl) = Ga(phi_a[k], phi_b[k, l])
#   vt_a, vt_b (m)                  q(vartheta_h) = Ga(vt_a, vt_b)
#   a1, a2, s2                      point estimates
#   gene: omega (p), u, mb, vb (p x m), s2
#                                   q(I_j = 1) = omega_j; given I_j = 1, q(U_jl = 1) = u_jl
#                                   and b_jl | U_jl = 1 ~ N(mb_jl, vb_jl); otherwise
#                                   b_jl keeps its prior.
#   pi1, pi2                        fixed (grid point), or
#   q_pi = (a1, b1, a2, b2)         q(pi1) = Beta(a1, b1), q(pi2) = Beta(a2, b2)
#                                   (mean-field mode; pi1 = pi2 = NA)
# Every update maximizes the objective (ELBO plus the log priors of the point
# estimates a1, a2, s2 and r) in its block, so the objective cannot decrease.

vb_gamma_Elog <- function(a, b) digamma(a) - log(b)
vb_gamma_entropy <- function(a, b) a - log(b) + lgamma(a) + (1 - a) * digamma(a)

# KL(Ga(a, b) || Ga(a0, b0)), shape-rate parameterization.
vb_kl_gamma <- function(a, b, a0, b0) {
  (a - a0) * digamma(a) - lgamma(a) + lgamma(a0) + a0 * (log(b) - log(b0)) + a * (b0 - b) / b
}

# x * log(y) with 0 * log(anything) = 0, and x * y with 0 * y = 0 (y may be -Inf).
vb_xlogy <- function(x, y) ifelse(x == 0, 0, x * log(y))
vb_xy <- function(x, y) ifelse(x == 0, 0, x * y)

# E[log pi] and E[log(1 - pi)] of pi1 (l1, l0) and pi2 (l2, l2m): under q(pi) in
# mean-field mode, else at the fixed values (a grid point).
vb_pi_logs <- function(vs) {
  b <- vs$q_pi
  if (is.null(b)) return(vb_pi_logs_fixed(vs$pi1, vs$pi2))
  list(l1 = digamma(b[1]) - digamma(b[1] + b[2]), l0 = digamma(b[2]) - digamma(b[1] + b[2]),
       l2 = digamma(b[3]) - digamma(b[3] + b[4]), l2m = digamma(b[4]) - digamma(b[3] + b[4]))
}
vb_pi_logs_fixed <- function(pi1, pi2) {
  list(l1 = log(pi1), l0 = log1p(-pi1), l2 = log(pi2), l2m = log1p(-pi2))
}

# KL(Beta(a, b) || Beta(a0, b0)).
vb_kl_beta <- function(a, b, a0, b0) {
  lbeta(a0, b0) - lbeta(a, b) + (a - a0) * digamma(a) + (b - b0) * digamma(b) +
    (a0 - a + b0 - b) * digamma(a + b)
}

# KL(Bernoulli(a) || Bernoulli(p)).
vb_kl_bern <- function(a, p) vb_xlogy(a, a / p) + vb_xlogy(1 - a, (1 - a) / (1 - p))

# log(exp(a) + exp(b)), elementwise, allowing -Inf in either argument.
vb_logsumexp2 <- function(a, b) {
  mx <- pmax(a, b)
  mx + log1p(exp(-abs(a - b)))
}

# E[omega] / xi for omega ~ PG(xi, c): tanh(c/2) / (2c), 1/4 at c = 0.
vb_pg_mean1 <- function(c) {
  out <- tanh(c / 2) / (2 * c)
  small <- c < 1e-6
  out[small] <- 0.25 - c[small]^2 / 48
  out
}

# log(2 cosh(c/2)) for c >= 0.
vb_log2cosh <- function(c) c / 2 + log1p(exp(-c))

# Polya-Gamma lower bound on E_q[log p(y | theta)] for one observation with
# p(y | theta) = c(y) e^{kappa theta} / (1 + e^theta)^xi, kappa = y - xi/2, given
# E[theta], E[theta^2] and the tilt c (lc = log c(y)):
#   lc + kappa E[theta] - xi g(c) (E[theta^2] - c^2) / 2 - xi log(2 cosh(c/2)),
# g(c) = tanh(c/2)/(2c). It is tightest at c = sqrt(E[theta^2]); for binary
# traits it is the bound of Jaakkola and Jordan (2000), and with no variance
# in theta it equals log p(y | theta).
vb_pg_bound <- function(y, xi, Eth, Eth2, c, lc = 0) {
  lc + (y - xi / 2) * Eth - 0.5 * xi * vb_pg_mean1(c) * (Eth2 - c^2) - xi * vb_log2cosh(c)
}

# Packing of symmetric m x m matrices by columns of the upper triangle.
vb_pairs <- function(m) which(upper.tri(diag(m), diag = TRUE), arr.ind = TRUE)
vb_pack <- function(A, pairs) A[pairs]
# Weights so that sum(vb_pack(A) * w * vb_pack(B)) = tr(A B) for symmetric A, B.
vb_pack_w <- function(pairs) ifelse(pairs[, 1] == pairs[, 2], 1, 2)
vb_unpack <- function(v, pairs, m) {
  A <- matrix(0, m, m)
  A[pairs] <- v
  A[pairs[, 2:1, drop = FALSE]] <- v
  A
}

vb_Epsi <- function(vs) vs$psi_a / vs$psi_b
vb_Ephi <- function(vs) vs$phi_b^-1 * vs$phi_a
vb_Evt <- function(vs) vs$vt_a / vs$vt_b
vb_Eeta <- function(vs) cumprod(vb_Evt(vs))
vb_eta_idx <- function(vd) seq_len(vd$ne)
vb_lam_idx <- function(vs, vd) vd$ne + seq_len(vs$m)
vb_Lambda <- function(vs, vd) vs$th_m[, vb_lam_idx(vs, vd), drop = FALSE]

# E[lambda_kl^2] (q x m).
vb_Lambda2 <- function(vs, vd) {
  idx <- vb_lam_idx(vs, vd)
  v <- matrix(vapply(seq_len(vd$q), function(k) diag(vs$th_V[, , k])[idx], numeric(vs$m)),
              ncol = vs$m, byrow = TRUE)
  vb_Lambda(vs, vd)^2 + v
}

# Gene-effect moments: inclusion alpha_jl = omega_j u_jl, E[beta], Var(beta).
vb_alpha <- function(g) g$omega * g$u
vb_EB <- function(g) g$omega * g$u * g$mb

# Gene PIP as defined by pip(): P(I_j = 1 and U_jl = 1 for some l). Under the
# structured q the U_jl are independent given I_j = 1, so this is exact.
vb_gene_pip <- function(g) g$omega * (1 - apply(1 - g$u, 1, prod))

vb_VarB <- function(g) {
  a <- vb_alpha(g)
  a * (g$mb^2 + g$vb) - (a * g$mb)^2
}

# Mean of the factor-level covariate part C E[alpha] (n x m), or 0.
vb_Calpha <- function(vs, vd) if (vd$d_f > 0) vd$C %*% vs$al_m else 0

# xi and kappa of the Polya-Gamma bound (n x q; 0 for continuous traits).
vb_xi <- function(vs, vd) {
  xi <- vd$xi_base
  for (k in vd$idx_count) xi[, k] <- vd$Y[, k] + vs$r[k]
  xi
}

# Weights W and linear terms WY of the Gaussian pseudo-likelihood (n x q).
vb_weights <- function(vs, vd) {
  W <- matrix(0, vd$n, vd$q)
  WY <- W
  Epsi <- vb_Epsi(vs)
  for (k in vd$idx_cont) {
    W[, k] <- Epsi[k]
    WY[, k] <- Epsi[k] * vd$Y[, k]
  }
  if (length(vd$idx_disc)) {
    xi <- vb_xi(vs, vd)
    j <- vd$idx_disc
    W[, j] <- xi[, j] * vb_pg_mean1(vs$pgc[, j, drop = FALSE])
    WY[, j] <- vd$Y[, j] - xi[, j] / 2
  }
  list(W = W, WY = WY)
}

# E[theta] and E[theta^2] (n x q).
vb_theta_moments <- function(vs, vd) {
  vb_theta_moments_cpp(cbind(vd$Dfix, vs$EF), vs$th_m, vs$th_V, vs$VFpack, vd$ne)
}

# ---- Gene block -------------------------------------------------------------

# One sweep over the genes in `order`. For gene j the update is the exact
# conditional of (I_j, U_j., b_j.) given the expected residual of the other
# genes (Omega = I, so the factors separate):
#   r_jl = x_j'(E[G_.l] - sum_{k != j} x_k E[beta_kl]),  c_j = x_j'x_j
#   vb = 1 / (c_j + 1/s2),  mb = vb r_jl
#   log BF_jl = log(vb / s2) / 2 + mb^2 / (2 vb)
#   logit u_jl = logit pi2 + log BF_jl
#   logit omega_j = logit pi1 + sum_l log(1 - pi2 + pi2 BF_jl)
# In mean-field mode log pi and log(1 - pi) are replaced by their expectations
# under q(pi) (`logs`, see vb_pi_logs()).
# XtEF is X'E[G] (p x m), G = F minus the factor-level covariate part. With
# m = 1 and pi2 = 1 this is the coordinate update of varbvs (Carbonetto and
# Stephens 2012) with sigma = 1 and sa = s2.
vb_gene_sweep <- function(g, XtX, XtEF, pi1, pi2, order = seq_len(nrow(XtX)),
                          logs = vb_pi_logs_fixed(pi1, pi2)) {
  cdiag <- diag(XtX)
  EB <- vb_EB(g)
  XtR <- XtEF - XtX %*% EB
  lp1 <- logs$l1 - logs$l0
  lp2 <- logs$l2 - logs$l2m
  l1m <- logs$l2m
  lpi2 <- logs$l2
  for (j in order) {
    r <- XtR[j, ] + cdiag[j] * EB[j, ]
    v <- 1 / (cdiag[j] + 1 / g$s2)
    mb <- v * r
    lbf <- 0.5 * log(v / g$s2) + mb^2 / (2 * v)
    g$u[j, ] <- stats::plogis(lp2 + lbf)
    g$omega[j] <- stats::plogis(lp1 + sum(vb_logsumexp2(l1m, lpi2 + lbf)))
    g$mb[j, ] <- mb
    g$vb[j, ] <- v
    new <- g$omega[j] * g$u[j, ] * mb
    XtR <- XtR - outer(XtX[, j], new - EB[j, ])
    EB[j, ] <- new
  }
  g
}

# Mean-field q(pi1), q(pi2): conjugate Beta updates from the expected numbers of
# included genes and of included gene-factor pairs. Given I_j = 0 the U_jl keep
# their prior, so only the pairs of included genes inform pi2.
vb_update_q_pi <- function(vs, pr) {
  g <- vs$gene
  k1 <- sum(g$omega)
  k2 <- sum(g$omega * g$u)
  n2 <- k1 * ncol(g$u)
  vs$q_pi <- c(pr$pi1_beta[1] + k1, pr$pi1_beta[2] + length(g$omega) - k1,
               pr$pi2_beta[1] + k2, pr$pi2_beta[2] + n2 - k2)
  vs
}

# s2: maximizer of the objective under its IG(s2_shape, s2_rate) prior,
#   s2 = (t2 + sum alpha (mb^2 + vb) / 2) / (t1 + 1 + sum alpha / 2).
vb_update_s2 <- function(g, pr) {
  a <- vb_alpha(g)
  g$s2 <- (pr$s2_rate + 0.5 * sum(a * (g$mb^2 + g$vb))) / (pr$s2_shape + 1 + 0.5 * sum(a))
  g
}

# Factor-level covariate effects: with Omega = I the factors separate and
# q(alpha_.l) = N(V C'(E[F_.l] - X E[beta_.l]), V), V = (C'C + I / alpha_var)^-1.
vb_update_alpha_f <- function(vs, vd, pr) {
  vs$al_V <- chol2inv(chol(vd$CtC + diag(1 / pr$alpha_var, vd$d_f)))
  vs$al_m <- vs$al_V %*% crossprod(vd$C, vs$EF - vb_X(vs, vd) %*% vb_EB(vs$gene))
  vs
}

# ---- Factor model -----------------------------------------------------------

# q(t_k): Gaussian with precision sum_i W_ik E[D_i D_i'] + prior precision and
# mean V sum_i WY_ik E[D_i].
vb_update_theta <- function(vs, vd, pr) {
  wt <- vb_weights(vs, vd)
  prior_prec <- cbind(1 / pr$mu_var, matrix(1 / pr$alpha_var, vd$q, vd$dt),
                      vb_Ephi(vs) * rep(vb_Eeta(vs), each = vd$q))
  res <- vb_theta_update_cpp(cbind(vd$Dfix, vs$EF), wt$W, wt$WY, vs$VFpack, vd$ne, prior_prec)
  vs$th_m <- res$th_m
  vs$th_V <- res$th_V
  vs
}

# q(psi_k) = Ga(a_sigma + n/2, b_sigma + E||y_k - theta_k||^2 / 2), continuous traits.
vb_update_psi <- function(vs, vd, pr, mom = vb_theta_moments(vs, vd)) {
  for (k in vd$idx_cont) {
    y <- vd$Y[, k]
    S <- sum(y^2) - 2 * sum(y * mom$Eth[, k]) + sum(mom$Eth2[, k])
    vs$psi_a[k] <- pr$a_sigma + vd$n / 2
    vs$psi_b[k] <- pr$b_sigma + 0.5 * S
  }
  vs
}

# Polya-Gamma tilting: c_ik = sqrt(E[theta_ik^2]) maximizes the bound.
vb_update_pg <- function(vs, vd, mom = vb_theta_moments(vs, vd)) {
  j <- vd$idx_disc
  if (length(j)) vs$pgc[, j] <- sqrt(mom$Eth2[, j, drop = FALSE])
  vs
}

# NB dispersion r_k: maximizer of the objective under its Ga(r_shape, r_rate)
# prior, with c_ik = sqrt(E[theta_ik^2]) (so the omega term drops out):
#   f(r) = sum_i [lgamma(y + r) - lgamma(r) - r (log(2 cosh(c/2)) + E[theta]/2)]
#          + (r_shape - 1) log r - r_rate r,
# which is concave in r.
# sum_i [lgamma(y_i + r) - lgamma(r)] = sum_t N_t log(r + t), N_t = #{i: y_i > t},
# so the search costs max(y) logs per evaluation instead of n lgammas.
vb_update_r <- function(vs, vd, pr, mom = vb_theta_moments(vs, vd), r_range = c(1e-3, 1e4)) {
  for (k in vd$idx_count) {
    tab <- vd$count_tab[[as.character(k)]]
    lin <- sum(vb_log2cosh(vs$pgc[, k]) + mom$Eth[, k] / 2)
    vs$r[k] <- vb_r_update_cpp(tab, lin, pr$r_shape, pr$r_rate, vs$r[k], log(r_range[1]),
                               log(r_range[2]))
  }
  vs
}

# Ridge move for count traits. The data identify mu_k + log r_k far better than
# either, so coordinate updates of mu_k and r_k zig-zag along that ridge. This
# moves (log r_k, E[mu_k]) to (log r_k + s, E[mu_k] - s), with s maximizing the
# objective (c_ik fixed; E[theta] shifts by -s, Var(theta) is unchanged):
#   f(s) = sum_t N_t log(r + t) - sum_i xi_i log(2 cosh(c_i/2)) + sum_i kappa_i E[theta_i]
#          - sum_i xi_i g_i (E[theta_i^2] - c_i^2) / 2 + log prior(r) - E[mu]^2 / (2 mu_var),
# with r = r0 e^s, xi = y + r, kappa = (y - r)/2, g = tanh(c/2)/(2c). s = 0 is the
# current state, so the objective cannot decrease.
vb_ridge_r_mu <- function(vs, vd, pr, mom = vb_theta_moments(vs, vd), s_range = c(-5, 5)) {
  for (k in vd$idx_count) {
    tab <- vd$count_tab[[as.character(k)]]
    y <- vd$Y[, k]
    cc <- vs$pgc[, k]
    g <- vb_pg_mean1(cc)
    l2c <- vb_log2cosh(cc)
    e1 <- mom$Eth[, k]
    e2 <- mom$Eth2[, k]
    r0 <- vs$r[k]
    m0 <- vs$th_m[k, 1]
    n <- vd$n
    # The sums over i are linear in r and quadratic in s: precompute their parts.
    sy <- sum(y)
    s_yl2c <- sum(y * l2c)
    s_l2c <- sum(l2c)
    s_ye1 <- sum(y * e1)
    s_e1 <- sum(e1)
    q_y <- c(sum(y * g * (e2 - cc^2)), sum(y * g * e1), sum(y * g))
    q_1 <- c(sum(g * (e2 - cc^2)), sum(g * e1), sum(g))
    # objective as a function of the shift s: see vb_ridge_cpp()
    lo <- max(s_range[1], log(1e-3 / r0))
    hi <- min(s_range[2], log(1e4 / r0))
    opt <- vb_ridge_cpp(tab, r0, m0, n, sy, s_yl2c, s_l2c, s_ye1, s_e1, q_y, q_1,
                        pr$r_shape, pr$r_rate, pr$mu_var, lo, hi)
    if (opt[2] > 0) {
      vs$r[k] <- r0 * exp(opt[1])
      vs$th_m[k, 1] <- m0 - opt[1]
    }
  }
  vs
}

# Joint shift of the factor means and the intercepts. Moving every E[F_i] by
# delta and E[mu_k] by -E[lambda_k]' delta leaves E[theta] unchanged; with
# alternating updates of q(F) and q(t_k) the means crawl along this direction
# when the loadings are strong. The objective is quadratic in delta (c_ik
# fixed), -delta' A delta / 2 - delta' b + const, with
#   A = n I + sum_k (sum_i W_ik) V_k[lam, lam] + sum_k E[lambda_k] E[lambda_k]' / mu_var
#   b = sum_i R_i + sum_k V_k[lam, ] sum_i W_ik E[D_i] - sum_k E[lambda_k] E[mu_k] / mu_var,
# R_i = E[F_i] - E[B]' x_i - E[alpha]' c_i, so delta = -A^-1 b is the exact maximizer.
vb_shift_F_mu <- function(vs, vd, pr) {
  m <- vs$m
  wt <- vb_weights(vs, vd)
  lam <- vb_lam_idx(vs, vd)
  ED <- cbind(vd$Dfix, vs$EF)
  R <- vs$EF - vb_X(vs, vd) %*% vb_EB(vs$gene) - vb_Calpha(vs, vd)
  A <- diag(vd$n, m)
  b <- colSums(R)
  L <- vb_Lambda(vs, vd)
  for (k in seq_len(vd$q)) {
    V <- vs$th_V[, , k]
    A <- A + sum(wt$W[, k]) * V[lam, lam, drop = FALSE] + tcrossprod(L[k, ]) / pr$mu_var
    b <- b + drop(V[lam, , drop = FALSE] %*% colSums(wt$W[, k] * ED)) - L[k, ] * vs$th_m[k, 1] / pr$mu_var
  }
  delta <- -drop(solve(A, b))
  vs$EF <- sweep(vs$EF, 2, delta, `+`)
  vs$th_m[, 1] <- vs$th_m[, 1] - drop(L %*% delta)
  vs
}

# q(phi_kl) = Ga((nu_k + 1)/2, (nu_k + E[eta_l] E[lambda_kl^2]) / 2).
vb_update_phi <- function(vs, vd) {
  vs$phi_a <- (vd$nu + 1) / 2
  vs$phi_b <- (vd$nu + sweep(vb_Lambda2(vs, vd), 2, vb_Eeta(vs), `*`)) / 2
  vs
}

# q(vartheta_h), h = 1..m in turn:
#   shape a_h + q (m - h + 1) / 2,
#   rate 1 + sum_{l >= h} E[eta_l without vartheta_h] sum_k E[phi_kl] E[lambda_kl^2] / 2.
vb_update_vartheta <- function(vs, vd) {
  m <- vs$m
  W <- colSums(vb_Ephi(vs) * vb_Lambda2(vs, vd))
  for (h in seq_len(m)) {
    Evt <- vb_Evt(vs)
    l <- h:m
    eta_minus <- cumprod(Evt)[l] / Evt[h]
    vs$vt_a[h] <- (if (h == 1L) vs$a1 else vs$a2) + vd$q * (m - h + 1) / 2
    vs$vt_b[h] <- 1 + 0.5 * sum(eta_minus * W[l])
  }
  vs
}

# a1, a2: maximizers of sum_h E log Ga(vartheta_h; a_h, 1) + log prior, with
# the Ga(shape, rate) prior of fmgpt_priors() truncated to a > 1. The objective
# is concave in a, so optimize() finds the maximum.
vb_update_a <- function(vs, pr, a_max = 100) {
  Elv <- vb_gamma_Elog(vs$vt_a, vs$vt_b)
  obj <- function(a, S, nh, prior) (a - 1) * S - nh * lgamma(a) + (prior[1] - 1) * log(a) - prior[2] * a
  vs$a1 <- stats::optimize(obj, c(1, a_max), S = Elv[1], nh = 1, prior = pr$a1_prior,
                           maximum = TRUE, tol = 1e-10)$maximum
  if (vs$m > 1L) {
    vs$a2 <- stats::optimize(obj, c(1, a_max), S = sum(Elv[-1]), nh = vs$m - 1, prior = pr$a2_prior,
                             maximum = TRUE, tol = 1e-10)$maximum
  }
  vs
}

# q(F_i) = N(V_i h_i, V_i) with V_i^-1 = I + sum_k W_ik E[lambda_k lambda_k'] and
#   h_i = sum_k (WY_ik E[lambda_k] - W_ik E[lambda_k eta_k'] d_i) + E[B]' x_i + E[alpha]' c_i,
# where eta_k = (mu_k, [alpha_k]) and d_i = (1, [c_i]) (vb_F_kernel, C++).
vb_update_F <- function(vs, vd) {
  wt <- vb_weights(vs, vd)
  lam <- vb_lam_idx(vs, vd)
  eta <- vb_eta_idx(vd)
  Lpack <- matrix(0, vd$q, nrow(vd$pairs))
  H <- wt$WY %*% vb_Lambda(vs, vd) + vb_X(vs, vd) %*% vb_EB(vs$gene)
  if (vd$d_f > 0) H <- H + vd$C %*% vs$al_m
  for (k in seq_len(vd$q)) {
    tk <- vs$th_m[k, ]
    Ett <- vs$th_V[, , k] + tcrossprod(tk)
    Lpack[k, ] <- vb_pack(Ett[lam, lam, drop = FALSE], vd$pairs)
    H <- H - (wt$W[, k] * vd$Dfix) %*% t(Ett[lam, eta, drop = FALSE])
  }
  res <- vb_F_kernel(wt$W %*% Lpack, H)
  vs$EF <- res$EF
  vs$VFpack <- res$VFpack
  vs$logdetVF <- res$logdet
  vs
}

# One CAVI sweep over all blocks.
vb_sweep <- function(vs, vd, pr) {
  if (isTRUE(vd$joint)) vs <- vb_update_grex(vs, vd, pr)
  target <- vs$EF
  if (vd$d_f > 0) target <- target - vd$C %*% vs$al_m
  vs$gene <- vb_gene_sweep(vs$gene, vb_XtX(vs, vd), crossprod(vb_X(vs, vd), target),
                           vs$pi1, vs$pi2, logs = vb_pi_logs(vs))
  if (!is.null(vs$q_pi)) vs <- vb_update_q_pi(vs, pr)
  if (isTRUE(vs$update_s2)) vs$gene <- vb_update_s2(vs$gene, pr)
  if (vd$d_f > 0) vs <- vb_update_alpha_f(vs, vd, pr)
  vs <- vb_update_theta(vs, vd, pr)
  mom <- vb_theta_moments(vs, vd)
  vs <- vb_update_psi(vs, vd, pr, mom)
  vs <- vb_update_pg(vs, vd, mom)
  vs <- vb_update_r(vs, vd, pr, mom)
  if (length(vd$idx_count)) vs <- vb_ridge_r_mu(vs, vd, pr, mom)
  vs <- vb_update_phi(vs, vd)
  vs <- vb_update_vartheta(vs, vd)
  vs <- vb_update_a(vs, pr)
  vs <- vb_update_F(vs, vd)
  vs <- vb_shift_F_mu(vs, vd, pr)
  vs
}

# ---- Objective ---------------------------------------------------------------

# ELBO plus the log priors of the point estimates (a1, a2 up to their
# truncation constants, s2, r). Returned with its parts as attribute "parts".
vb_elbo <- function(vs, vd, pr) {
  n <- vd$n
  q <- vd$q
  m <- vs$m
  K <- vd$ne + m
  lam <- vb_lam_idx(vs, vd)
  l2pi <- log(2 * pi)
  Ephi <- vb_Ephi(vs)
  Elphi <- vb_gamma_Elog(vs$phi_a, vs$phi_b)
  Evt <- vb_Evt(vs)
  Elvt <- vb_gamma_Elog(vs$vt_a, vs$vt_b)
  Eeta <- cumprod(Evt)
  Eleta <- cumsum(Elvt)
  L2 <- vb_Lambda2(vs, vd)
  mom <- vb_theta_moments(vs, vd)

  # phenotypes
  lik_y <- 0
  for (k in vd$idx_cont) {
    Ep <- vs$psi_a[k] / vs$psi_b[k]
    y <- vd$Y[, k]
    S <- sum(y^2) - 2 * sum(y * mom$Eth[, k]) + sum(mom$Eth2[, k])
    lik_y <- lik_y + n / 2 * (vb_gamma_Elog(vs$psi_a[k], vs$psi_b[k]) - l2pi) - 0.5 * Ep * S
  }
  if (length(vd$idx_disc)) {
    xi <- vb_xi(vs, vd)
    for (k in vd$idx_disc) {
      y <- vd$Y[, k]
      cc <- vs$pgc[, k]
      lik_y <- lik_y + sum(vb_pg_bound(y, xi[, k], mom$Eth[, k], mom$Eth2[, k], cc))
      if (k %in% vd$idx_count) {
        # sum_i lgamma(y_i + r) - lgamma(r) - lgamma(y_i + 1), from the count table
        tab <- vd$count_tab[[as.character(k)]]
        lik_y <- lik_y + vb_count_sum_cpp(tab, vs$r[k]) - tab$lfact
      }
    }
    lr <- vs$r[vd$idx_count]
    lik_y <- lik_y + sum((pr$r_shape - 1) * log(lr) - pr$r_rate * lr)
  }
  kl_psi <- if (length(vd$idx_cont)) {
    sum(vb_kl_gamma(vs$psi_a[vd$idx_cont], vs$psi_b[vd$idx_cont], pr$a_sigma, pr$b_sigma))
  } else 0

  # trait coefficients
  lp_th <- 0
  ent_th <- 0
  for (k in seq_len(q)) {
    V <- vs$th_V[, , k]
    Ett <- V + tcrossprod(vs$th_m[k, ])
    lp_th <- lp_th - 0.5 * K * l2pi - 0.5 * log(pr$mu_var) - 0.5 * Ett[1, 1] / pr$mu_var +
      0.5 * sum(Elphi[k, ] + Eleta) - 0.5 * sum(Ephi[k, ] * Eeta * L2[k, ])
    if (vd$dt > 0) {
      cv <- 1 + seq_len(vd$dt)
      lp_th <- lp_th - 0.5 * vd$dt * log(pr$alpha_var) - 0.5 * sum(diag(Ett)[cv]) / pr$alpha_var
    }
    ent_th <- ent_th + 0.5 * (K * (1 + l2pi) + as.numeric(determinant(V)$modulus))
  }
  kl_phi <- sum(vb_kl_gamma(vs$phi_a, vs$phi_b, vd$nu / 2, vd$nu / 2))
  a_h <- c(vs$a1, rep(vs$a2, m - 1L))
  lp_vt <- sum((a_h - 1) * Elvt - Evt - lgamma(a_h)) + sum(vb_gamma_entropy(vs$vt_a, vs$vt_b))
  lp_a <- (pr$a1_prior[1] - 1) * log(vs$a1) - pr$a1_prior[2] * vs$a1
  if (m > 1L) lp_a <- lp_a + (pr$a2_prior[1] - 1) * log(vs$a2) - pr$a2_prior[2] * vs$a2

  # factors
  g <- vs$gene
  R <- vs$EF - vb_X(vs, vd) %*% vb_EB(g) - vb_Calpha(vs, vd)
  diag_cols <- which(vd$pairs[, 1] == vd$pairs[, 2])
  quad <- sum(R^2) + sum(vs$VFpack[, diag_cols]) + sum(diag(vb_XtX(vs, vd)) * vb_VarB(g))
  # joint mode: variance of the GReX, E[X'X] - E[X]'E[X] = diag(D)
  if (isTRUE(vd$joint)) quad <- quad + sum(vs$Dg * rowSums(vb_EB(g)^2))
  lp_al <- 0
  if (vd$d_f > 0) {
    quad <- quad + m * sum(vd$CtC * vs$al_V)
    d <- vd$d_f
    lp_al <- m * (-0.5 * d * log(2 * pi * pr$alpha_var) + 0.5 * (d * (1 + l2pi) +
              as.numeric(determinant(vs$al_V)$modulus))) -
      (sum(vs$al_m^2) + m * sum(diag(vs$al_V))) / (2 * pr$alpha_var)
  }
  lik_f <- -0.5 * quad - n * m / 2 * l2pi + 0.5 * (n * m * (1 + l2pi) + vs$logdetVF)

  # gene block
  kl_norm <- 0.5 * (log(g$s2 / g$vb) + (g$vb + g$mb^2) / g$s2 - 1)
  L <- vb_pi_logs(vs)
  kl_ind <- function(a, l, l0) vb_xlogy(a, a) + vb_xlogy(1 - a, 1 - a) - vb_xy(a, l) - vb_xy(1 - a, l0)
  kl_gene <- sum(kl_ind(g$omega, L$l1, L$l0)) +
    sum(g$omega * rowSums(kl_ind(g$u, L$l2, L$l2m) + g$u * kl_norm))
  if (!is.null(vs$q_pi)) {
    b <- vs$q_pi
    kl_gene <- kl_gene + vb_kl_beta(b[1], b[2], pr$pi1_beta[1], pr$pi1_beta[2]) +
      vb_kl_beta(b[3], b[4], pr$pi2_beta[1], pr$pi2_beta[2])
  }
  lp_s2 <- -(pr$s2_shape + 1) * log(g$s2) - pr$s2_rate / g$s2

  parts <- c(lik_y = lik_y, kl_psi = -kl_psi, lp_theta = lp_th, ent_theta = ent_th,
             kl_phi = -kl_phi, vartheta = lp_vt, prior_a = lp_a, factors = lik_f,
             alpha_f = lp_al, kl_gene = -kl_gene, prior_s2 = lp_s2)
  if (isTRUE(vd$joint)) parts <- c(parts, vb_grex_elbo(vs, vd, pr))
  structure(sum(parts), parts = parts)
}
