# R-level full conditionals of the FM-GPT Gibbs sampler.
#
# Each function takes the sampler state `st` (a list), the prepared data `dat`
# and the hyperparameters `pr`, and returns the updated state. Heavy kernels
# live in src/fmgpt_kernels.cpp.

rinvgamma <- function(n, shape, rate) 1 / stats::rgamma(n, shape = shape, rate = rate)

# Natural parameter theta (n2 x q) of the phenotype model, optionally
# excluding the count overdispersion term u.
compute_theta <- function(st, dat, include_u = TRUE) {
  th <- tcrossprod(st$F_mat, st$Lambda)
  th <- th + rep(st$mu, each = dat$n2)
  if (dat$has_cov && dat$cov_level == "trait") th <- th + tcrossprod(dat$C, st$alpha)
  if (include_u && dat$count_od) th <- th + st$u
  th
}

# Step 1: negative binomial dispersion r_k (drawn before psi).
# (a) CRT draw of r_k given theta; (b) joint move of (r_k, mu_k) along the
# ridge mu_k + log r_k = const, on which the two are nearly unidentified
# separately. Both integrate psi out, so update_psi() must follow.
update_r <- function(st, dat, pr) {
  if (!length(dat$idx_count)) return(st)
  theta <- compute_theta(st, dat)
  for (k in dat$idx_count) {
    y <- dat$Y[, k]
    st$r[k] <- update_r_cpp(y, theta[, k], st$r[k], pr$r_shape, pr$r_rate)
    rm <- update_r_ridge_cpp(y, theta[, k] - st$mu[k], st$r[k], st$mu[k],
                             pr$r_shape, pr$r_rate, pr$mu_var)
    st$r[k] <- rm[1]
    st$mu[k] <- rm[2]
  }
  st
}

# Step 2: Polya-Gamma weights psi and augmented response Y_tilde.
update_psi <- function(st, dat) {
  if (length(dat$idx_cont)) st$Y_tilde[, dat$idx_cont] <- dat$Y[, dat$idx_cont]
  disc <- dat$idx_disc
  if (length(disc)) {
    theta <- compute_theta(st, dat)[, disc, drop = FALSE]
    xi <- dat$xi_base[, disc, drop = FALSE]
    if (length(dat$idx_count)) {
      cc <- match(dat$idx_count, disc)
      xi[, cc] <- xi[, cc] + rep(st$r[dat$idx_count], each = dat$n2)
    }
    psi <- matrix(rpg(as.numeric(xi), as.numeric(theta), dat$pg_sampler %||% "series"),
                  dat$n2, length(disc))
    psi <- pmax(psi, 1e-12)
    kappa <- dat$Y[, disc, drop = FALSE] - xi / 2
    st$psi[, disc] <- psi
    st$Y_tilde[, disc] <- kappa / psi
  }
  st
}

# Polya-Gamma PG(h, z) draws. Shape 1 (binary phenotypes) always uses the
# exact Devroye sampler. Other shapes (counts, h = y + r):
#   "series"  first 4 terms of the gamma series drawn exactly, remainder
#             replaced by a gamma variable with its exact mean and variance
#             (rpg_series_cpp); about 0.2 microseconds per draw at any shape.
#   "hybrid"  the sampler of FMGPT 0.2.0, kept for cross-checks: Devroye for
#             the integer part of h, a 20-term series with exact tail mean for
#             the fractional part (rpg_frac_cpp), and pg's saddle-point
#             sampler for h >= 13 (as in BayesLogit).
rpg <- function(h, z, sampler = c("series", "hybrid")) {
  sampler <- match.arg(sampler)
  if (sampler == "hybrid") return(rpg_hybrid(h, z))
  out <- numeric(length(h))
  one <- h == 1
  if (any(one)) out[one] <- pg::rpg_devroye(h[one], z[one])
  if (!all(one)) out[!one] <- rpg_series_cpp(h[!one], z[!one])
  out
}

rpg_hybrid <- function(h, z) {
  out <- numeric(length(h))
  big <- h >= 13
  if (any(big)) out[big] <- pg::rpg_hybrid(h[big], z[big])
  sm <- !big
  if (any(sm)) {
    hi <- floor(h[sm])
    zi <- z[sm]
    res <- rpg_frac_cpp(h[sm] - hi, zi)
    int <- hi >= 1
    if (any(int)) res[int] <- res[int] + pg::rpg_devroye(hi[int], zi[int])
    out[sm] <- res
  }
  out
}

# Step 3: optional count overdispersion u_ik ~ N(0, u_var_k) (diagonal; closed form).
update_u <- function(st, dat, pr) {
  if (!dat$count_od) return(st)
  theta0 <- compute_theta(st, dat, include_u = FALSE)
  for (k in dat$idx_count) {
    v <- 1 / (st$psi[, k] + 1 / st$u_var[k])
    st$u[, k] <- stats::rnorm(dat$n2, v * st$psi[, k] * (st$Y_tilde[, k] - theta0[, k]), sqrt(v))
    st$u_var[k] <- rinvgamma(1, pr$a_sigma + dat$n2 / 2, pr$b_sigma + sum(st$u[, k]^2) / 2)
  }
  st
}

# Step 4: residual variance tau_k^2 of continuous phenotypes (BD step 2).
update_tau2 <- function(st, dat, pr) {
  if (!length(dat$idx_cont)) return(st)
  theta <- compute_theta(st, dat)
  for (k in dat$idx_cont) {
    rss <- sum((dat$Y[, k] - theta[, k])^2)
    st$tau2[k] <- rinvgamma(1, pr$a_sigma + dat$n2 / 2, pr$b_sigma + rss / 2)
    st$psi[, k] <- 1 / st$tau2[k]
  }
  st
}

# Step 5: intercepts mu_k (and trait-level covariate effects alpha_k).
update_mu_alpha <- function(st, dat, pr) {
  trait_cov <- dat$has_cov && dat$cov_level == "trait"
  E <- st$Y_tilde - tcrossprod(st$F_mat, st$Lambda)
  if (dat$count_od) E <- E - st$u
  D <- if (trait_cov) cbind(1, dat$C) else matrix(1, dat$n2, 1)
  prior_prec <- if (trait_cov) c(1 / pr$mu_var, rep(1 / pr$alpha_var, dat$d)) else 1 / pr$mu_var
  for (k in seq_len(dat$q)) {
    w <- st$psi[, k]
    if (trait_cov) {
      P <- crossprod(D * w, D)
      diag(P) <- diag(P) + prior_prec
      h <- crossprod(D, w * E[, k])
      R <- chol(P)
      draw <- backsolve(R, forwardsolve(t(R), h) + stats::rnorm(ncol(D)))
      st$mu[k] <- draw[1]
      st$alpha[k, ] <- draw[-1]
    } else {
      P <- sum(w) + prior_prec
      st$mu[k] <- stats::rnorm(1, sum(w * E[, k]) / P, sqrt(1 / P))
    }
  }
  st
}

# Residual of the augmented response after removing everything except F Lambda'.
factor_response <- function(st, dat) {
  E <- st$Y_tilde - rep(st$mu, each = dat$n2)
  if (dat$has_cov && dat$cov_level == "trait") E <- E - tcrossprod(dat$C, st$alpha)
  if (dat$count_od) E <- E - st$u
  E
}

# Prior mean of F: X_hat B (+ C alpha for factor-level covariates).
factor_prior_mean <- function(st, dat) {
  M <- xhat_times(st, dat, st$B)
  if (dat$has_cov && dat$cov_level == "factor") M <- M + dat$C %*% st$alpha
  M
}

# X_hat %*% A for plug-in (fixed X_hat) and joint (X_hat = Z_gwas Gamma) modes.
xhat_times <- function(st, dat, A) {
  if (dat$mode == "plugin") dat$X_hat %*% A else dat$Z_gwas %*% (st$Gamma %*% A)
}

# Steps 6-7: factor scores, loadings and the multiplicative gamma process.
update_factor_block <- function(st, dat, pr) {
  E <- factor_response(st, dat)
  st$F_mat <- update_F_cpp(E, st$psi, st$Lambda, factor_prior_mean(st, dat), diag(ncol(st$Lambda)),
                           dat$idx_cont - 1L, dat$idx_disc - 1L)
  if (is_spike_slab(st)) {
    eta <- if (is_cusp(st)) 1 / st$theta else cumprod(st$vartheta)
    res <- update_Lambda_ss_cpp(E, st$psi, st$F_mat, st$phi, eta, st$rho,
                                st$Z_Lambda, st$Lambdatilde, dat$const_psi)
    st$Lambda <- res$Lambda
    st$Lambdatilde <- res$Lambdatilde
    st$Z_Lambda <- res$Z
    st <- update_rho(st, dat, pr)
    if (is_cusp(st)) return(update_cusp(st, dat, pr))
  } else {
    st$Lambda <- update_Lambda_cpp(E, st$psi, st$F_mat, st$phi, cumprod(st$vartheta),
                                   dat$const_psi)
  }
  st <- update_mgp(st, dat, pr)
  st
}

# Spike-and-slab: per-factor inclusion probabilities
# rho_l | Z ~ Beta(a_rho + n_l, b_rho + q - n_l), n_l = sum_k z_kl.
# Hierarchical rho: rho_l | Z, mu ~ Beta(kappa mu + n_l, kappa (1 - mu) + q - n_l),
# then mu | rho by a slice-sampling update.
update_rho <- function(st, dat, pr) {
  n_on <- colSums(st$Z_Lambda)
  if (is_rho_common(st)) {
    # one rho for all factors: rho | Z ~ Beta(a + sum n_l, b + q m - sum n_l)
    ab <- pr$rho_beta %||% c(1, 1)
    n <- sum(n_on)
    st$rho <- rep(stats::rbeta(1, ab[1] + n, ab[2] + dat$q * length(n_on) - n), length(n_on))
    return(st)
  }
  if (is_rho_hierarchical(st)) {
    kappa <- rho_kappa(pr, dat)
    st$rho <- stats::rbeta(length(n_on), kappa * st$rho_mu + n_on,
                           kappa * (1 - st$rho_mu) + dat$q - n_on)
    st$rho_mu <- update_rho_mu(st$rho_mu, st$rho, kappa, pr$rho_mu_beta %||% c(1, 1))
    return(st)
  }
  ab <- pr$rho_beta %||% c(1, 1)
  st$rho <- stats::rbeta(length(n_on), ab[1] + n_on, ab[2] + dat$q - n_on)
  st
}

rho_kappa <- function(pr, dat) pr$rho_kappa %||% dat$q

# Stick-breaking weights omega_h = v_h prod_{j<h} (1 - v_j) (v_H = 1).
stick_weights <- function(v) v * cumprod(c(1, 1 - v[-length(v)]))

# CUSP column block (column_prior = "cusp"), after the loading kernel:
# 1. For each column l, a joint draw of (c_l, theta_l, excluded lambdatilde)
#    given the included slab values lambdatilde_{S,l} (S = rows with z_kl = 1):
#      P(c_l = h) propto omega_h f_h, f_h the density of lambdatilde_{S,l}
#      given phi with theta_l integrated out: N(0, theta_inf / phi_kl) for
#      h <= l (spike, inactive); the inverse-gamma marginal for h > l (slab,
#      active). The factors prod sqrt(phi_kl / (2 pi)) cancel. Then
#      theta_l | c_l (theta_inf, or IG(a + n/2, b + sum_S phi lambdatilde^2 / 2))
#      and the excluded lambdatilde from N(0, theta_l / phi_kl). The excluded
#      values are not in the likelihood, so this is an exact block draw.
# 2. v_h | c ~ Beta(1 + #{c_l = h}, alpha + #{c_l > h}), h < H; v_H = 1.
# There are no local scales under CUSP (phi_kl = 1, as in Legramanti et al.):
# with Student-t local scales a small phi_kl lets the spike N(0, theta_inf /
# phi_kl) fit large loadings, and columns with clear signal switched to
# inactive in a large share of draws.
update_cusp <- function(st, dat, pr) {
  q <- dat$q
  H <- ncol(st$Lambda)
  a <- pr$cusp_theta[1]
  b <- pr$cusp_theta[2]
  tinf <- pr$cusp_theta_inf
  lom <- log(stick_weights(st$cusp_v))
  for (l in seq_len(H)) {
    S <- st$Z_Lambda[, l] > 0.5
    n <- sum(S)
    ss <- sum(st$phi[S, l] * st$Lambdatilde[S, l]^2)
    lp <- lom + ifelse(seq_len(H) <= l, cusp_log_spike(n, ss, tinf), cusp_log_slab(n, ss, a, b))
    w <- exp(lp - max(lp))
    st$cusp_c[l] <- min(H, sum(cumsum(w) < stats::runif(1) * sum(w)) + 1L)
    st$theta[l] <- if (st$cusp_c[l] > l) 1 / stats::rgamma(1, a + n / 2, b + ss / 2) else tinf
    if (n < q) st$Lambdatilde[!S, l] <- stats::rnorm(q - n, 0, sqrt(st$theta[l] / st$phi[!S, l]))
  }
  if (H > 1) {
    cnt <- tabulate(st$cusp_c, H)
    above <- rev(cumsum(rev(cnt)))[-1]          # #{c_l > h}, h = 1..H-1
    st$cusp_v <- c(stats::rbeta(H - 1, 1 + cnt[-H], pr$cusp_alpha + above), 1)
  } else {
    st$cusp_v <- 1
  }
  st
}

cusp_log_spike <- function(n, ss, tinf) -0.5 * n * log(tinf) - 0.5 * ss / tinf
cusp_log_slab <- function(n, ss, a, b) {
  a * log(b) + lgamma(a + n / 2) - lgamma(a) - (a + n / 2) * log(b + ss / 2)
}

# CUSP adaptation (Legramanti et al. 2020): with H* active columns, drop the
# inactive ones but keep one inactive spare when H* < H - 1, otherwise add an
# inactive column (up to m_max). Kept columns keep their order with the spare
# last; their sticks are kept by position and v_H = 1.
adapt_cusp <- function(st, dat, pr, m_max, add_init = "zero") {
  H <- ncol(st$Lambda)
  act <- st$cusp_c > seq_len(H)
  Hs <- sum(act)
  if (Hs < H - 1) {
    keep <- c(which(act), max(which(!act)))
    v <- st$cusp_v
    st <- drop_factors(st, dat, keep)
    Hn <- length(keep)
    st$cusp_c <- c(rep(Hn, Hs), Hn)
    st$cusp_v <- c(v[seq_len(Hn - 1)], 1)
    return(st)
  }
  if (H >= m_max) return(st)
  st <- add_factor(st, dat, pr, add_init)
  st$cusp_c <- c(st$cusp_c, H + 1L)
  st$cusp_v <- c(st$cusp_v[-H], stats::rbeta(1, 1, pr$cusp_alpha), 1)
  st
}
# Log density of x = logit(mu) given rho, up to a constant:
#   log Beta(mu; a, b) + sum_l log Beta(rho_l; kappa mu, kappa (1 - mu))
#   + log(mu (1 - mu))  (Jacobian of mu = plogis(x)).
rho_mu_logdens <- function(x, rho, kappa, ab) {
  lmu <- stats::plogis(x, log.p = TRUE)
  l1mu <- stats::plogis(-x, log.p = TRUE)
  mu <- exp(lmu)
  a <- kappa * mu
  b <- kappa * (1 - mu)
  if (!(a > 0 && b > 0)) return(-Inf)
  lr <- log(pmax(rho, .Machine$double.xmin))
  l1r <- log1p(-pmin(rho, 1 - .Machine$double.eps))
  ab[1] * lmu + ab[2] * l1mu +
    length(rho) * (lgamma(kappa) - lgamma(a) - lgamma(b)) + sum((a - 1) * lr + (b - 1) * l1r)
}

# One stepping-out / shrinkage slice-sampling update (Neal, 2003) of mu on the
# logit scale. The width w changes only the number of density evaluations,
# not the invariant distribution.
update_rho_mu <- function(mu, rho, kappa, ab, w = 1, max_steps = 50L) {
  slice_update(stats::qlogis(mu), function(x) rho_mu_logdens(x, rho, kappa, ab),
               w, max_steps, transform = stats::plogis)
}

slice_update <- function(x0, logdens, w = 1, max_steps = 50L, transform = identity) {
  ly <- logdens(x0) - stats::rexp(1)
  lo <- x0 - w * stats::runif(1)
  hi <- lo + w
  j <- 0L
  while (j < max_steps && logdens(lo) > ly) { lo <- lo - w; j <- j + 1L }
  j <- 0L
  while (j < max_steps && logdens(hi) > ly) { hi <- hi + w; j <- j + 1L }
  for (i in seq_len(200L)) {
    x1 <- lo + (hi - lo) * stats::runif(1)
    if (logdens(x1) > ly) return(transform(x1))
    if (x1 < x0) lo <- x1 else hi <- x1
  }
  transform(x0)  # numerically degenerate slice: stay
}

# Degrees of freedom of the local shrinkage for each phenotype (row of Lambda):
# `nu`, or `nu_discrete` for binary and count phenotypes when it is set.
nu_rows <- function(dat, pr) {
  nu <- rep(pr$nu, dat$q)
  if (!is.null(pr$nu_discrete)) nu[dat$idx_disc] <- pr$nu_discrete
  nu
}

# Under spike-and-slab the MGP is the prior of the slab values lambdatilde
# (which exist for every k, l), so the same updates apply to them.
update_mgp <- function(st, dat, pr) {
  q <- dat$q
  m <- ncol(st$Lambda)
  L2 <- if (is_spike_slab(st)) st$Lambdatilde^2 else st$Lambda^2
  eta <- cumprod(st$vartheta)
  # local shrinkage phi_kl ~ Ga((nu_k + 1)/2, (nu_k + eta_l lambda_kl^2)/2)
  nu <- nu_rows(dat, pr)
  st$phi <- matrix(stats::rgamma(q * m, shape = rep((nu + 1) / 2, m),
                                 rate = (nu + sweep(L2, 2, eta, `*`)) / 2), q, m)
  S <- colSums(st$phi * L2)
  # sequential global shrinkage vartheta_h (BD step 5)
  for (h in seq_len(m)) {
    eta_h <- cumprod(st$vartheta)[h:m] / st$vartheta[h]
    shape <- (if (h == 1) st$a1 else st$a2) + q * (m - h + 1) / 2
    st$vartheta[h] <- stats::rgamma(1, shape = shape, rate = 1 + 0.5 * sum(eta_h * S[h:m]))
  }
  st$a1 <- update_mgp_shape(st$a1, st$vartheta[1], pr$a1_prior)
  st$a2 <- update_mgp_shape(st$a2, st$vartheta[-1], pr$a2_prior)
  st
}

# Random-walk Metropolis-Hastings for a > 1 on z = log(a - 1).
update_mgp_shape <- function(a, vartheta, prior, step = 0.5) {
  logpost <- function(a) {
    stats::dgamma(a, prior[1], prior[2], log = TRUE) +
      sum(stats::dgamma(vartheta, shape = a, rate = 1, log = TRUE))
  }
  z <- log(a - 1)
  a_new <- 1 + exp(z + stats::rnorm(1, 0, step))
  log_acc <- logpost(a_new) - logpost(a) + log(a_new - 1) - log(a - 1)
  if (is.finite(log_acc) && log(stats::runif(1)) < log_acc) a_new else a
}

# Step 9: factor-level covariate effects alpha (d x m) ~ MN(M, V, I).
update_alpha_factor <- function(st, dat, pr) {
  if (!(dat$has_cov && dat$cov_level == "factor")) return(st)
  G <- st$F_mat - xhat_times(st, dat, st$B)
  V <- chol2inv(chol(dat$CtC + diag(1 / pr$alpha_var, dat$d)))
  M <- V %*% crossprod(dat$C, G)
  Z <- matrix(stats::rnorm(length(M)), nrow(M), ncol(M))
  st$alpha <- M + t(chol(V)) %*% Z
  st
}

# Step 10: gene effects, indicators and their hyperparameters.
# gene_update = "conditional" (0.6.0 and earlier) draws b_j, then I_j | b_j, then each
# U_jl | b_j, U_j(-l) (update_B_block_cpp). "collapsed" (default) draws gene j's block
# (b_j, I_j, U_j.) jointly, integrating b_j and U_j out of the draw of I_j
# (update_B_collapsed_cpp), stores the Rao-Blackwellized inclusion
# probabilities in st$pip_rb, and draws pi2 and s2 without the prior draws of
# the excluded entries (update_gene_hyper_blocked()).
update_gene_block <- function(st, dat, pr) {
  G <- st$F_mat
  if (dat$has_cov && dat$cov_level == "factor") G <- G - dat$C %*% st$alpha
  if (dat$mode == "plugin") {
    S_xx <- dat$XtX
    S_xg <- crossprod(dat$X_hat, G)
  } else {
    S_xx <- st$S_xx
    S_xg <- crossprod(st$Gamma, crossprod(dat$Z_gwas, G))
  }
  if (identical(dat$gene_update, "collapsed")) {
    res <- update_B_collapsed_cpp(S_xx, S_xg, st$b, st$I_beta, st$U_beta, st$s2, st$pi1, st$pi2)
    st$pip_rb <- as.numeric(res$pip_rb)
  } else {
    res <- update_B_block_cpp(S_xx, S_xg, st$b, st$I_beta, st$U_beta, diag(ncol(st$b)),
                              st$s2, st$pi1, st$pi2)
  }
  st$b <- res$b
  st$I_beta <- as.numeric(res$I_beta)
  st$U_beta <- res$U_beta
  st$B <- res$B
  p <- nrow(st$b)
  m <- ncol(st$b)
  st$pi1 <- stats::rbeta(1, pr$pi1_beta[1] + sum(st$I_beta), pr$pi1_beta[2] + p - sum(st$I_beta))
  if (identical(dat$gene_update, "collapsed")) return(update_gene_hyper_blocked(st, pr))
  st$pi2 <- stats::rbeta(1, pr$pi2_beta[1] + sum(st$U_beta), pr$pi2_beta[2] + p * m - sum(st$U_beta))
  st$s2 <- rinvgamma(1, pr$s2_shape + p * m / 2,
                     pr$s2_rate + 0.5 * sum(st$b^2))
  st
}

# pi2 and s2 under gene_update = "collapsed". The values of U_jl for excluded
# genes (I_j = 0) and of b_jl for excluded entries (I_j U_jl = 0) are not in
# the likelihood: given pi2 and s2 they are draws from their priors. Drawing
# pi2 or s2 from all p m values, as the conditional update does, makes them
# move in small steps. Instead, two exact block draws:
#   (pi2, U of excluded genes) | U of included genes:
#     pi2 ~ Beta(a + sum_{I_j = 1} U_jl, b + m n_I - sum_{I_j = 1} U_jl),
#     then U_jl ~ Bern(pi2) for I_j = 0;
#   (s2, excluded b) | included b:
#     s2 ~ IG(shape + n_on / 2, rate + sum_{I_j U_jl = 1} b_jl^2 / 2),
#     then b_jl ~ N(0, s2) for I_j U_jl = 0.
# B = I U b is unchanged.
update_gene_hyper_blocked <- function(st, pr) {
  m <- ncol(st$b)
  inc <- st$I_beta == 1
  n_U <- sum(st$U_beta[inc, ])
  st$pi2 <- stats::rbeta(1, pr$pi2_beta[1] + n_U, pr$pi2_beta[2] + m * sum(inc) - n_U)
  if (any(!inc)) st$U_beta[!inc, ] <- as.numeric(stats::runif(sum(!inc) * m) < st$pi2)
  on <- st$U_beta == 1 & inc
  st$s2 <- rinvgamma(1, pr$s2_shape + sum(on) / 2, pr$s2_rate + 0.5 * sum(st$b[on]^2))
  if (any(!on)) st$b[!on] <- stats::rnorm(sum(!on), 0, sqrt(st$s2))
  st
}

# Step 11: adaptive truncation of the number of factors (BD section 3.2).
# Drops exactly the redundant columns; when none are redundant, adds one column
# (loadings started at zero or drawn from the prior, see add_factor()). A column is redundant
# when fewer than `min_loadings` of its loadings reach `epsilon` in absolute
# value. With truncation = "standardized" the loadings are first put on the
# latent-correlation scale (standardized_loadings()); truncation = "raw" and
# min_loadings = 1 is the rule of BD (all |lambda_kl| < epsilon). This step only
# changes the adaptation, not the target.
adapt_factors <- function(st, dat, pr, epsilon, m_max, truncation = "standardized",
                          min_loadings = 2L, add_init = "zero") {
  if (is_cusp(st)) return(adapt_cusp(st, dat, pr, m_max, add_init))
  red <- redundant_factors(st, dat, epsilon, truncation, min_loadings)
  if (!any(red$redundant)) {
    if (ncol(st$Lambda) >= m_max) return(st)
    return(add_factor(st, dat, pr, add_init))
  }
  keep <- which(!red$redundant)
  if (!length(keep)) keep <- which.max(colSums(red$L^2))
  drop_factors(st, dat, keep)
}

# Which columns adapt_factors() drops: a logical vector `redundant` and the
# loadings `L` the rule looked at (used to keep one column if all are redundant).
redundant_factors <- function(st, dat, epsilon, truncation = "standardized", min_loadings = 2L) {
  if (is_spike_slab(st)) {
    # spike-and-slab: a column is redundant when fewer than min_loadings
    # loadings are nonzero
    L <- st$Lambda
    redundant <- colSums(st$Z_Lambda) < min(min_loadings, dat$q)
  } else {
    L <- if (truncation == "standardized") standardized_loadings(st, dat) else st$Lambda
    redundant <- colSums(abs(L) >= epsilon) < min(min_loadings, dat$q)
  }
  list(redundant = redundant, L = L)
}

# Variance v_k of the latent residual of each phenotype on the scale of theta:
# tau_k^2 (continuous), pi^2/3 (logistic latent variable of a binary trait) and,
# for negative binomial counts, the trigamma approximation of Nakagawa, Johnson
# and Schielzeth (2017), trigamma(1 / (1/ybar_k + 1/r_k)). It tends to
# trigamma(r_k), the variance of the log-gamma mixing term, as the mean grows.
latent_residual_var <- function(st, dat) {
  v <- numeric(dat$q)
  v[dat$idx_cont] <- st$tau2[dat$idx_cont]
  v[dat$idx_bin] <- pi^2 / 3
  k <- dat$idx_count
  if (length(k)) {
    ybar <- colMeans(dat$Y[, k, drop = FALSE])
    v[k] <- trigamma(1 / (1 / ybar + 1 / st$r[k]))
  }
  v
}

# Pieces of the latent variance of each phenotype at the current state: the
# factor terms lambda_kl^2 Var(F_l) (q x m), the variance of the rest of theta
# (trait-level covariates, count overdispersion u) and the latent residual v_k.
latent_variance <- function(st, dat) {
  varF <- colMeans(st$F_mat^2) - colMeans(st$F_mat)^2
  theta <- compute_theta(st, dat)
  rest <- theta - tcrossprod(st$F_mat, st$Lambda)
  list(factor = sweep(st$Lambda^2, 2, varF, `*`),
       rest = colMeans(rest^2) - colMeans(rest)^2,
       theta = colMeans(theta^2) - colMeans(theta)^2,
       resid = latent_residual_var(st, dat))
}

# Standardized loadings
#   lambda*_kl = lambda_kl sd(F_l) / sqrt(sum_h lambda_kh^2 Var(F_h) + Var(rest_k) + v_k),
# the correlation-scale loading of the latent-response formulation with
# orthogonal factors (residual covariance I). They lie in (-1, 1), are invariant to
# rescaling (Lambda, F) -> (Lambda D, F D^-1) and to the units of a continuous
# trait, and lambda*_kl^2 is the share of trait k's latent variance carried by
# factor l. An exploding loading has |lambda*| -> 1.
standardized_loadings <- function(st, dat, lv = latent_variance(st, dat)) {
  denom <- rowSums(lv$factor) + lv$rest + lv$resid
  sign(st$Lambda) * sqrt(lv$factor / denom)
}

# Communality h_k^2 = Var(theta_k) / (Var(theta_k) + v_k): the share of trait
# k's latent variance explained by the linear predictor, in [0, 1).
communality <- function(st, dat, lv = latent_variance(st, dat)) {
  lv$theta / (lv$theta + lv$resid)
}

drop_factors <- function(st, dat, keep) {
  st$Lambda <- st$Lambda[, keep, drop = FALSE]
  st$phi <- st$phi[, keep, drop = FALSE]
  st$vartheta <- st$vartheta[keep]
  st$F_mat <- st$F_mat[, keep, drop = FALSE]
  st$b <- st$b[, keep, drop = FALSE]
  st$U_beta <- st$U_beta[, keep, drop = FALSE]
  st$B <- st$B[, keep, drop = FALSE]
  if (dat$has_cov && dat$cov_level == "factor") st$alpha <- st$alpha[, keep, drop = FALSE]
  if (is_spike_slab(st)) {
    st$Z_Lambda <- st$Z_Lambda[, keep, drop = FALSE]
    st$Lambdatilde <- st$Lambdatilde[, keep, drop = FALSE]
    st$rho <- st$rho[keep]
  }
  if (is_cusp(st)) st$theta <- st$theta[keep]
  st
}

# init = "prior" draws the new loadings from their prior ([BD]); init = "zero"
# starts them at the prior mean 0, so the next sweep draws F_new from its prior
# and lambda_new from its full conditional given that F_new.
add_factor <- function(st, dat, pr, init = "zero") {
  q <- dat$q
  p <- nrow(st$b)
  nu <- nu_rows(dat, pr)
  phi_new <- if (is_cusp(st)) rep(1, q) else stats::rgamma(q, nu / 2, nu / 2)
  if (is_cusp(st)) {
    # CUSP: the new column is inactive, its slab values drawn at theta_inf
    vt_new <- NA_real_
    eta_new <- 1 / pr$cusp_theta_inf
  } else {
    vt_new <- stats::rgamma(1, st$a2, 1)
    eta_new <- prod(st$vartheta) * vt_new
  }
  lam_new <- if (init == "zero") numeric(q) else stats::rnorm(q, 0, sqrt(1 / (phi_new * eta_new)))
  b_new <- stats::rnorm(p, 0, sqrt(st$s2))
  U_new <- as.numeric(stats::runif(p) < st$pi2)
  B_new <- st$I_beta * U_new * b_new
  st$Lambda <- cbind(st$Lambda, lam_new)
  st$phi <- cbind(st$phi, phi_new)
  st$vartheta <- c(st$vartheta, vt_new)
  st$b <- cbind(st$b, b_new)
  st$U_beta <- cbind(st$U_beta, U_new)
  st$B <- cbind(st$B, B_new)
  f_mean <- xhat_times(st, dat, matrix(B_new, ncol = 1))
  if (dat$has_cov && dat$cov_level == "factor") {
    a_new <- stats::rnorm(dat$d, 0, sqrt(pr$alpha_var))
    st$alpha <- cbind(st$alpha, a_new)
    f_mean <- f_mean + dat$C %*% a_new
  }
  st$F_mat <- cbind(st$F_mat, f_mean + stats::rnorm(dat$n2))
  if (is_spike_slab(st)) {
    # the new column starts with every indicator off (loadings exactly 0), its
    # slab values and rho from their priors; with init = "prior" lam_new is
    # already a prior draw of the slab
    lt_new <- if (init == "zero") stats::rnorm(q, 0, sqrt(1 / (phi_new * eta_new))) else lam_new
    st$Lambda[, ncol(st$Lambda)] <- 0
    st$Lambdatilde <- cbind(st$Lambdatilde, lt_new)
    st$Z_Lambda <- cbind(st$Z_Lambda, 0)
    st$rho <- c(st$rho, if (is_rho_common(st)) {
      st$rho[1]
    } else if (is_rho_hierarchical(st)) {
      kappa <- rho_kappa(pr, dat)
      stats::rbeta(1, kappa * st$rho_mu, kappa * (1 - st$rho_mu))
    } else {
      ab <- pr$rho_beta %||% c(1, 1)
      stats::rbeta(1, ab[1], ab[2])
    })
    dimnames(st$Lambdatilde) <- dimnames(st$Z_Lambda) <- NULL
    if (is_cusp(st)) st$theta <- c(st$theta, pr$cusp_theta_inf)
  }
  dimnames(st$Lambda) <- dimnames(st$phi) <- dimnames(st$b) <- NULL
  dimnames(st$U_beta) <- dimnames(st$B) <- dimnames(st$F_mat) <- NULL
  if (!is.null(st$alpha)) dimnames(st$alpha) <- NULL
  st
}
