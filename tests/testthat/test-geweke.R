# Geweke (2004) "getting it right" test of the complete Gibbs sweep.
#
# Marginal-conditional simulator: draw (theta, data) from prior x likelihood.
# Successive-conditional simulator: alternate one Gibbs sweep theta | data with
# data | theta. Both target the same joint distribution, so the means of test
# functions must agree. An error in any full conditional shows up as a large
# z-score. Proper, light-tailed hyperpriors keep the test functions' variances
# finite; correctness of the conditionals does not depend on the hyperparameters.

geweke_priors <- function() {
  fmgpt_priors(nu = 30, a1_prior = c(40, 10), a2_prior = c(40, 10), a_sigma = 6,
               b_sigma = 3, mu_var = 0.5, alpha_var = 0.3, s2_shape = 6, s2_rate = 1,
               Omega_df_extra = 6, r_shape = 20, r_rate = 4, upsilon2_shape = 6,
               upsilon2_rate = 1, sigma2_shape = 6, sigma2_rate = 3, pi_gamma = c(2, 2),
               pi1_beta = c(2, 2), pi2_beta = c(2, 2))
}

rtrunc_gamma1 <- function(shape, rate) {
  repeat {
    a <- rgamma(1, shape, rate)
    if (a > 1) return(a)
  }
}

rinvwish <- function(df, S) {
  W <- stats::rWishart(1, df, chol2inv(chol(S)))[, , 1]
  chol2inv(chol(W))
}

geweke_setup <- function(mode, Omega, n2 = 30, n1 = 25, p = 3, m = 2) {
  set.seed(100)
  q <- 3
  types <- c("continuous", "binary", "count")
  Y0 <- cbind(rnorm(n2), rbinom(n2, 1, 0.5), rpois(n2, 2))
  C <- matrix(rnorm(n2), n2, 1)
  if (mode == "plugin") {
    dat <- FMGPT:::prepare_data(Y0, types, matrix(rnorm(n2 * p), n2, p), NULL, NULL, NULL, NULL,
                                C, "factor", Omega, FALSE)
  } else {
    snp_gene <- rep(seq_len(p), each = 2)
    Zr <- matrix(rbinom(n1 * 2 * p, 2, 0.3), n1)
    Zg <- matrix(rbinom(n2 * 2 * p, 2, 0.3), n2)
    dat <- FMGPT:::prepare_data(Y0, types, NULL, Zr, matrix(rnorm(n1 * p), n1, p), Zg, snp_gene,
                                C, "factor", Omega, FALSE)
  }
  dat$m <- m
  dat
}

# Draw every parameter from its prior (fixed m).
prior_state <- function(dat, pr) {
  m <- dat$m; q <- dat$q; p <- dat$p; n2 <- dat$n2
  st <- list()
  st$a1 <- rtrunc_gamma1(pr$a1_prior[1], pr$a1_prior[2])
  st$a2 <- rtrunc_gamma1(pr$a2_prior[1], pr$a2_prior[2])
  st$vartheta <- c(rgamma(1, st$a1, 1), rgamma(m - 1, st$a2, 1))
  st$phi <- matrix(rgamma(q * m, pr$nu / 2, pr$nu / 2), q, m)
  st$Lambda <- matrix(rnorm(q * m, 0, sqrt(1 / sweep(st$phi, 2, cumprod(st$vartheta), `*`))), q, m)
  st$mu <- rnorm(q, 0, sqrt(pr$mu_var))
  st$tau2 <- rep(NA_real_, q)
  st$tau2[dat$idx_cont] <- 1 / rgamma(length(dat$idx_cont), pr$a_sigma, pr$b_sigma)
  st$r <- rep(NA_real_, q)
  st$r[dat$idx_count] <- rgamma(length(dat$idx_count), pr$r_shape, pr$r_rate)
  st$u <- matrix(0, n2, q)
  st$u_var <- rep(NA_real_, q)
  st$pi1 <- rbeta(1, pr$pi1_beta[1], pr$pi1_beta[2])
  st$pi2 <- rbeta(1, pr$pi2_beta[1], pr$pi2_beta[2])
  st$s2 <- 1 / rgamma(1, pr$s2_shape, pr$s2_rate)
  st$Omega <- if (dat$Omega_type == "full") rinvwish(m + pr$Omega_df_extra, diag(m)) else diag(m)
  st$Omega_inv <- chol2inv(chol(st$Omega))
  Lo <- t(chol(st$Omega))
  st$b <- matrix(rnorm(p * m), p, m) %*% t(Lo) * sqrt(st$s2)
  st$I_beta <- rbinom(p, 1, st$pi1)
  st$U_beta <- matrix(rbinom(p * m, 1, st$pi2), p, m)
  st$B <- st$b * st$U_beta * st$I_beta
  st$alpha <- matrix(rnorm(dat$d * m), dat$d, m) %*% t(Lo) * sqrt(pr$alpha_var)
  if (dat$mode == "joint") {
    gx <- dat$gx
    gs <- list(pi_gamma = rbeta(p, pr$pi_gamma[1], pr$pi_gamma[2]),
               sigma2 = 1 / rgamma(p, pr$sigma2_shape, pr$sigma2_rate),
               upsilon2 = 1 / rgamma(p, pr$upsilon2_shape, pr$upsilon2_rate))
    gs$I_gamma <- rbinom(gx$G, 1, gs$pi_gamma[gx$snp_gene])
    gs$gamma <- gs$I_gamma * rnorm(gx$G, 0, sqrt(gs$sigma2 * gs$upsilon2)[gx$snp_gene])
    st$grex <- gs
    st$Gamma <- FMGPT:::gamma_matrix(gs$gamma, gx$snp_gene, p)
    st$S_xx <- crossprod(st$Gamma, dat$ZGtZG %*% st$Gamma)
  }
  st$F_mat <- FMGPT:::factor_prior_mean(st, dat) + matrix(rnorm(n2 * m), n2, m) %*% t(Lo)
  st$psi <- matrix(1, n2, q)
  st$Y_tilde <- matrix(0, n2, q)
  st
}

# Draw the data (Y, and X_ref in joint mode) given the parameters.
draw_data <- function(st, dat) {
  theta <- FMGPT:::compute_theta(st, dat)
  n2 <- dat$n2
  Y <- dat$Y
  for (k in dat$idx_cont) Y[, k] <- theta[, k] + rnorm(n2, 0, sqrt(st$tau2[k]))
  for (k in dat$idx_bin) Y[, k] <- rbinom(n2, 1, plogis(theta[, k]))
  for (k in dat$idx_count) Y[, k] <- rnbinom(n2, size = st$r[k], prob = 1 - plogis(theta[, k]))
  dat$Y <- Y
  dat$xi_base[, dat$idx_count] <- Y[, dat$idx_count]
  if (dat$mode == "joint") {
    gx <- dat$gx
    X <- gx$Z_ref %*% st$Gamma + matrix(rnorm(gx$n1 * dat$p), gx$n1, dat$p) %*% diag(sqrt(st$grex$sigma2))
    dat$gx$ZRtx <- vapply(seq_len(gx$G), function(d) sum(gx$Z_ref[, d] * X[, gx$snp_gene[d]]), 0)
    dat$gx$xtx <- colSums(X^2)
  }
  dat
}

test_functions <- function(st, dat) {
  out <- c(s2 = st$s2, pi1 = st$pi1, pi2 = st$pi2, nI = sum(st$I_beta), B2 = mean(st$B^2),
           b2 = mean(st$b^2), L2 = mean(st$Lambda^2), L1 = mean(st$Lambda[, 1]^2),
           a1 = st$a1, a2 = st$a2, vt1 = st$vartheta[1], vt2 = st$vartheta[2],
           mu = mean(st$mu), mu2 = mean(st$mu^2), tau2 = mean(st$tau2, na.rm = TRUE),
           r = mean(st$r, na.rm = TRUE), F2 = mean(st$F_mat^2), alpha2 = mean(st$alpha^2),
           phi = mean(st$phi))
  if (dat$Omega_type == "full") out <- c(out, Om11 = st$Omega[1, 1], Om12 = st$Omega[1, 2])
  if (dat$mode == "joint") {
    g <- st$grex
    out <- c(out, g2 = mean(g$gamma^2), nIg = sum(g$I_gamma), sig2 = mean(g$sigma2),
             ups2 = mean(g$upsilon2), pig = mean(g$pi_gamma))
  }
  out
}

# Monte Carlo standard error of the successive-conditional means uses the
# effective sample size: the loadings mix slowly (autocorrelation time ~60), so
# naive or short-batch standard errors would understate it.
run_geweke <- function(mode, Omega, M = 8000, Tsc = 30000) {
  pr <- geweke_priors()
  dat0 <- geweke_setup(mode, Omega)
  mc <- t(replicate(M, test_functions(prior_state(dat0, pr), dat0)))
  st <- prior_state(dat0, pr)
  dat <- draw_data(st, dat0)
  sc <- matrix(NA_real_, Tsc, ncol(mc))
  for (t in seq_len(Tsc)) {
    st <- FMGPT:::gibbs_sweep(st, dat, pr)
    dat <- draw_data(st, dat)
    sc[t, ] <- test_functions(st, dat)
  }
  ess <- coda::effectiveSize(coda::mcmc(sc))
  z <- (colMeans(mc) - colMeans(sc)) / sqrt(apply(mc, 2, var) / M + apply(sc, 2, var) / ess)
  stats::setNames(z, colnames(mc))
}

test_that("Geweke test: plug-in GReX, Omega = I", {
  skip_on_cran()
  skip_if_not_installed("coda")
  set.seed(2024)
  z <- run_geweke("plugin", "identity")
  expect_true(all(abs(z) < 4.5), info = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test: plug-in GReX, full Omega", {
  skip_on_cran()
  skip_if_not_installed("coda")
  set.seed(2025)
  z <- run_geweke("plugin", "full")
  expect_true(all(abs(z) < 4.5), info = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test: joint GReX (Eq. 1-4)", {
  skip_on_cran()
  skip_if_not_installed("coda")
  set.seed(2026)
  z <- run_geweke("joint", "identity")
  expect_true(all(abs(z) < 4.5), info = paste(names(z), round(z, 2), collapse = " "))
})
