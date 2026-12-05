# Variational Bayes (CAVI) for FM-GPT: coordinate updates and the evidence
# lower bound (ELBO). Phase 0: continuous phenotypes, plug-in GReX, no
# covariates, fixed number of factors. The model is that of fmgpt() with the
# MGP loading prior; see plans/vb-plan.md for the variational family.
#
# Variational state `vs` (one grid point of (pi1, pi2)):
#   EF (n x m), VF (m x m)          q(F_i) = N(EF[i, ], VF), shared covariance
#   th_m (q x (m+1)), th_V (m+1, m+1, q)
#                                   q(mu_k, lambda_k) = N(th_m[k, ], th_V[, , k])
#   psi_a, psi_b (q)                q(1/tau_k^2) = Ga(psi_a, psi_b)
#   phi_a (scalar), phi_b (q x m)   q(phi_kl) = Ga(phi_a, phi_b)
#   vt_a, vt_b (m)                  q(vartheta_h) = Ga(vt_a, vt_b)
#   a1, a2, s2                      point estimates
#   omega (p), u, mb, vb (p x m)    gene block (structured paired family):
#       q(I_j = 1) = omega_j; given I_j = 1, q(U_jl = 1) = u_jl and
#       b_jl | U_jl = 1 ~ N(mb_jl, vb_jl); otherwise b_jl keeps its prior.
#   pi1, pi2                        fixed (grid point)
# Every update below maximizes the objective (ELBO plus the log priors of the
# point-estimated a1, a2 and s2) in its block, so the objective cannot decrease.

vb_gamma_E <- function(a, b) a / b
vb_gamma_Elog <- function(a, b) digamma(a) - log(b)
vb_gamma_entropy <- function(a, b) a - log(b) + lgamma(a) + (1 - a) * digamma(a)

# KL(Ga(a, b) || Ga(a0, b0)), shape-rate parameterization.
vb_kl_gamma <- function(a, b, a0, b0) {
  (a - a0) * digamma(a) - lgamma(a) + lgamma(a0) + a0 * (log(b) - log(b0)) + a * (b0 - b) / b
}

# x * log(y) with 0 * log(anything) = 0.
vb_xlogy <- function(x, y) ifelse(x == 0, 0, x * log(y))

# KL(Bernoulli(a) || Bernoulli(p)).
vb_kl_bern <- function(a, p) vb_xlogy(a, a / p) + vb_xlogy(1 - a, (1 - a) / (1 - p))

# log(exp(a) + exp(b)), elementwise, allowing -Inf in either argument.
vb_logsumexp2 <- function(a, b) {
  mx <- pmax(a, b)
  mx + log1p(exp(-abs(a - b)))
}

vb_Epsi <- function(vs) vs$psi_a / vs$psi_b
vb_Ephi <- function(vs) vs$phi_a / vs$phi_b
vb_Evt <- function(vs) vs$vt_a / vs$vt_b
vb_Eeta <- function(vs) cumprod(vb_Evt(vs))
vb_lam_idx <- function(vs) 1L + seq_len(vs$m)
vb_Lambda <- function(vs) vs$th_m[, vb_lam_idx(vs), drop = FALSE]

# E[lambda_kl^2] (q x m).
vb_Lambda2 <- function(vs) {
  idx <- vb_lam_idx(vs)
  v <- t(vapply(seq_len(nrow(vs$th_m)), function(k) diag(vs$th_V[, , k])[idx], numeric(vs$m)))
  if (vs$m == 1L) v <- matrix(v, ncol = 1L)
  vb_Lambda(vs)^2 + v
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

# Second-moment matrix of the design D_i = (1, F_i) summed over i, and the
# cross products D'y_k ((m+1) x q).
vb_design_moments <- function(vs, vd) {
  m <- vs$m
  idx <- vb_lam_idx(vs)
  S1 <- matrix(0, m + 1L, m + 1L)
  S1[1, 1] <- vd$n
  cs <- colSums(vs$EF)
  S1[1, idx] <- cs
  S1[idx, 1] <- cs
  S1[idx, idx] <- crossprod(vs$EF) + vd$n * vs$VF
  YD <- rbind(vd$sumY, crossprod(vs$EF, vd$Y))
  list(S1 = S1, YD = YD)
}

# ---- Gene block -------------------------------------------------------------

# One sweep over the genes in `order`. For gene j the update is the exact
# conditional of (I_j, U_j., b_j.) given the expected residual of the other
# genes (Omega = I, so the factors separate):
#   r_jl = x_j'(E[F_.l] - sum_{k != j} x_k E[beta_kl]),  c_j = x_j'x_j
#   vb = 1 / (c_j + 1/s2),  mb = vb r_jl
#   log BF_jl = log(vb / s2) / 2 + mb^2 / (2 vb)
#   logit u_jl = logit pi2 + log BF_jl
#   logit omega_j = logit pi1 + sum_l log(1 - pi2 + pi2 BF_jl)
# XtEF is X'E[F] (p x m). With m = 1 and pi2 = 1 this is the coordinate update
# of varbvs (Carbonetto and Stephens 2012) with sigma = 1 and sa = s2.
vb_gene_sweep <- function(g, XtX, XtEF, pi1, pi2, order = seq_len(nrow(XtX))) {
  cdiag <- diag(XtX)
  EB <- vb_EB(g)
  XtR <- XtEF - XtX %*% EB
  lp1 <- stats::qlogis(pi1)
  lp2 <- stats::qlogis(pi2)
  l1m <- log1p(-pi2)
  lpi2 <- log(pi2)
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

# s2: maximizer of the objective under its IG(s2_shape, s2_rate) prior,
#   s2 = (t2 + sum alpha (mb^2 + vb) / 2) / (t1 + 1 + sum alpha / 2).
vb_update_s2 <- function(g, pr) {
  a <- vb_alpha(g)
  g$s2 <- (pr$s2_rate + 0.5 * sum(a * (g$mb^2 + g$vb))) / (pr$s2_shape + 1 + 0.5 * sum(a))
  g
}

# ---- Factor model -----------------------------------------------------------

# q(mu_k, lambda_k): Gaussian with precision Epsi_k S1 + diag(1/mu_var, E[phi_k.] E[eta])
# and mean V Epsi_k D'y_k.
vb_update_theta <- function(vs, vd, pr) {
  dm <- vb_design_moments(vs, vd)
  Epsi <- vb_Epsi(vs)
  Ephi <- vb_Ephi(vs)
  Eeta <- vb_Eeta(vs)
  for (k in seq_len(vd$q)) {
    P <- Epsi[k] * dm$S1
    diag(P) <- diag(P) + c(1 / pr$mu_var, Ephi[k, ] * Eeta)
    V <- chol2inv(chol(P))
    vs$th_V[, , k] <- V
    vs$th_m[k, ] <- drop(V %*% (Epsi[k] * dm$YD[, k]))
  }
  vs
}

# q(1/tau_k^2) = Ga(a_sigma + n/2, b_sigma + E||y_k - D theta_k||^2 / 2).
vb_update_psi <- function(vs, vd, pr) {
  dm <- vb_design_moments(vs, vd)
  for (k in seq_len(vd$q)) {
    mk <- vs$th_m[k, ]
    Ett <- vs$th_V[, , k] + tcrossprod(mk)
    S <- vd$sumY2[k] - 2 * sum(mk * dm$YD[, k]) + sum(Ett * dm$S1)
    vs$psi_b[k] <- pr$b_sigma + 0.5 * S
  }
  vs$psi_a <- rep(pr$a_sigma + vd$n / 2, vd$q)
  vs
}

# q(phi_kl) = Ga((nu + 1)/2, (nu + E[eta_l] E[lambda_kl^2]) / 2).
vb_update_phi <- function(vs, pr) {
  vs$phi_a <- (pr$nu + 1) / 2
  vs$phi_b <- (pr$nu + sweep(vb_Lambda2(vs), 2, vb_Eeta(vs), `*`)) / 2
  vs
}

# q(vartheta_h), h = 1..m in turn:
#   shape a_h + q (m - h + 1) / 2,
#   rate 1 + sum_{l >= h} E[eta_l without vartheta_h] sum_k E[phi_kl] E[lambda_kl^2] / 2.
vb_update_vartheta <- function(vs, vd) {
  m <- vs$m
  W <- colSums(vb_Ephi(vs) * vb_Lambda2(vs))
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

# q(F_i) = N(VF h_i, VF) with VF^-1 = I + sum_k E[psi_k] E[lambda_k lambda_k'] and
# h_i = sum_k E[psi_k] (E[lambda_k] y_ik - E[lambda_k mu_k]) + E[B]' x_i.
vb_update_F <- function(vs, vd) {
  m <- vs$m
  idx <- vb_lam_idx(vs)
  Epsi <- vb_Epsi(vs)
  P <- diag(m)
  hc <- numeric(m)
  for (k in seq_len(vd$q)) {
    V <- vs$th_V[, , k]
    mk <- vs$th_m[k, ]
    P <- P + Epsi[k] * (V[idx, idx, drop = FALSE] + tcrossprod(mk[idx]))
    hc <- hc + Epsi[k] * (V[idx, 1] + mk[idx] * mk[1])
  }
  vs$VF <- chol2inv(chol(P))
  H <- vd$Y %*% (Epsi * vb_Lambda(vs)) + vd$X %*% vb_EB(vs$gene)
  H <- sweep(H, 2, hc)
  vs$EF <- H %*% vs$VF
  vs
}

# One CAVI sweep over all blocks.
vb_sweep <- function(vs, vd, pr) {
  vs$gene <- vb_gene_sweep(vs$gene, vd$XtX, crossprod(vd$X, vs$EF), vs$pi1, vs$pi2)
  if (isTRUE(vs$update_s2)) vs$gene <- vb_update_s2(vs$gene, pr)
  vs <- vb_update_theta(vs, vd, pr)
  vs <- vb_update_psi(vs, vd, pr)
  vs <- vb_update_phi(vs, pr)
  vs <- vb_update_vartheta(vs, vd)
  vs <- vb_update_a(vs, pr)
  vs <- vb_update_F(vs, vd)
  vs
}

# ---- Objective ---------------------------------------------------------------

# ELBO plus the log priors of the point estimates (a1, a2 up to their
# truncation constants, s2). Returned with its parts as attribute "parts".
vb_elbo <- function(vs, vd, pr) {
  n <- vd$n
  q <- vd$q
  m <- vs$m
  idx <- vb_lam_idx(vs)
  l2pi <- log(2 * pi)
  Epsi <- vb_Epsi(vs)
  Elpsi <- vb_gamma_Elog(vs$psi_a, vs$psi_b)
  Ephi <- vb_Ephi(vs)
  Elphi <- vb_gamma_Elog(vs$phi_a, vs$phi_b)
  Evt <- vb_Evt(vs)
  Elvt <- vb_gamma_Elog(vs$vt_a, vs$vt_b)
  Eeta <- cumprod(Evt)
  Eleta <- cumsum(Elvt)
  dm <- vb_design_moments(vs, vd)
  L2 <- vb_Lambda2(vs)

  # phenotypes
  lik_y <- 0
  ent_th <- 0
  lp_th <- 0
  for (k in seq_len(q)) {
    mk <- vs$th_m[k, ]
    V <- vs$th_V[, , k]
    Ett <- V + tcrossprod(mk)
    S <- vd$sumY2[k] - 2 * sum(mk * dm$YD[, k]) + sum(Ett * dm$S1)
    lik_y <- lik_y + n / 2 * (Elpsi[k] - l2pi) - 0.5 * Epsi[k] * S
    lp_th <- lp_th - 0.5 * (m + 1) * l2pi - 0.5 * log(pr$mu_var) - 0.5 * Ett[1, 1] / pr$mu_var +
      0.5 * sum(Elphi[k, ] + Eleta) - 0.5 * sum(Ephi[k, ] * Eeta * L2[k, ])
    ent_th <- ent_th + 0.5 * ((m + 1) * (1 + l2pi) + as.numeric(determinant(V)$modulus))
  }
  kl_psi <- sum(vb_kl_gamma(vs$psi_a, vs$psi_b, pr$a_sigma, pr$b_sigma))
  kl_phi <- sum(vb_kl_gamma(vs$phi_a, vs$phi_b, pr$nu / 2, pr$nu / 2))
  a_h <- c(vs$a1, rep(vs$a2, m - 1L))
  lp_vt <- sum((a_h - 1) * Elvt - Evt - lgamma(a_h)) + sum(vb_gamma_entropy(vs$vt_a, vs$vt_b))
  lp_a <- (pr$a1_prior[1] - 1) * log(vs$a1) - pr$a1_prior[2] * vs$a1
  if (m > 1L) lp_a <- lp_a + (pr$a2_prior[1] - 1) * log(vs$a2) - pr$a2_prior[2] * vs$a2

  # factors
  g <- vs$gene
  EB <- vb_EB(g)
  R <- vs$EF - vd$X %*% EB
  quad <- sum(R^2) + n * sum(diag(vs$VF)) + sum(diag(vd$XtX) * vb_VarB(g))
  lik_f <- -0.5 * quad - n * m / 2 * l2pi +
    n / 2 * (m * (1 + l2pi) + as.numeric(determinant(vs$VF)$modulus))

  # gene block
  kl_norm <- 0.5 * (log(g$s2 / g$vb) + (g$vb + g$mb^2) / g$s2 - 1)
  kl_gene <- sum(vb_kl_bern(g$omega, vs$pi1)) +
    sum(g$omega * rowSums(vb_kl_bern(g$u, vs$pi2) + g$u * kl_norm))
  lp_s2 <- -(pr$s2_shape + 1) * log(g$s2) - pr$s2_rate / g$s2

  parts <- c(lik_y = lik_y, lp_theta = lp_th, ent_theta = ent_th, kl_psi = -kl_psi,
             kl_phi = -kl_phi, vartheta = lp_vt, prior_a = lp_a, factors = lik_f,
             kl_gene = -kl_gene, prior_s2 = lp_s2)
  structure(sum(parts), parts = parts)
}
