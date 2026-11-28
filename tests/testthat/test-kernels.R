test_that("B block matches the dense-Kronecker reference (Omega = I and full)", {
  set.seed(1)
  n <- 40; p <- 4; m <- 3
  X <- matrix(rnorm(n * p), n, p) + 0.5 * rnorm(n)  # correlated GReX
  G <- matrix(rnorm(n * m), n, m)
  b <- matrix(rnorm(p * m, 0, 0.3), p, m)
  I <- c(1, 0, 1, 1)
  U <- matrix(rbinom(p * m, 1, 0.6), p, m)
  for (W in list(diag(m), solve(rand_spd(m)))) {
    set.seed(42)
    cpp <- FMGPT:::update_B_block_cpp(crossprod(X), crossprod(X, G), b, I, U, W, 0.2, 0.4, 0.6)
    set.seed(42)
    ref <- ref_B_block(X, G, b, I, U, W, 0.2, 0.4, 0.6)
    expect_equal(cpp$b, ref$b, tolerance = 1e-8)
    expect_equal(as.numeric(cpp$I_beta), ref$I_beta)
    expect_equal(cpp$U_beta, ref$U_beta)
    expect_equal(cpp$B, ref$B, tolerance = 1e-8)
  }
})

test_that("old b_j covariance (supplement step 6) is exact only for diagonal Omega", {
  set.seed(3)
  m <- 3; s2 <- 0.5; c0 <- 30; z <- c(1, 0, 1)
  old_cov <- function(Om) {
    k <- 1 / (c0 + 1 / s2)
    Ds <- diag(ifelse(z == 1, sqrt(k), sqrt(s2)))
    Ds %*% Om %*% Ds
  }
  exact_cov <- function(Om) {
    W <- solve(Om)
    solve(c0 * diag(z) %*% W %*% diag(z) + W / s2)
  }
  Om_diag <- diag(c(0.5, 1, 2))
  expect_equal(old_cov(Om_diag), exact_cov(Om_diag), tolerance = 1e-12)
  Om_full <- rand_spd(m)
  expect_gt(max(abs(old_cov(Om_full) - exact_cov(Om_full))), 1e-3)
})

test_that("gamma block (joint Eq. 1) matches the n-level reference", {
  set.seed(2)
  n1 <- 30; n2 <- 50; p <- 3; m <- 2
  snp_gene <- rep(1:p, times = c(3, 2, 4))
  Gs <- length(snp_gene)
  ZR <- matrix(rnorm(n1 * Gs), n1, Gs)
  ZG <- matrix(rnorm(n2 * Gs), n2, Gs)
  XR <- matrix(rnorm(n1 * p), n1, p)
  Gmat <- matrix(rnorm(n2 * m), n2, m)
  B <- rbind(c(0.5, 0), c(0, 0), c(0.3, -0.4))
  gamma <- rnorm(Gs, 0, 0.3)
  I_gamma <- rep(1, Gs)
  sigma2 <- c(0.8, 1, 0.6); upsilon2 <- c(0.2, 0.3, 0.5); pi_gamma <- c(0.4, 0.5, 0.6)
  gend <- cumsum(table(snp_gene)) - 1L
  gstart <- c(0L, head(gend, -1) + 1L)
  ZRtx <- vapply(seq_len(Gs), function(d) sum(ZR[, d] * XR[, snp_gene[d]]), 0)
  for (W in list(diag(m), solve(rand_spd(m)))) {
    set.seed(7)
    cpp <- FMGPT:::update_gamma_block_cpp(crossprod(ZR), ZRtx, colSums(XR^2), crossprod(ZG),
                                          crossprod(ZG, Gmat), B, W, as.integer(gstart),
                                          as.integer(gend), gamma, I_gamma, sigma2, upsilon2,
                                          pi_gamma, n1, 1, 0.1, 0.5, 0.2, 1, 1, TRUE)
    set.seed(7)
    ref <- ref_gamma_block(ZR, XR, ZG, Gmat, B, W, snp_gene, gamma, I_gamma, sigma2,
                           upsilon2, pi_gamma, 1, 0.1, 0.5, 0.2, 1, 1)
    expect_equal(as.numeric(cpp$gamma), ref$gamma, tolerance = 1e-8)
    expect_equal(as.numeric(cpp$I_gamma), ref$I_gamma)
    expect_equal(as.numeric(cpp$sigma2), ref$sigma2, tolerance = 1e-8)
    expect_equal(as.numeric(cpp$upsilon2), ref$upsilon2, tolerance = 1e-8)
    expect_equal(as.numeric(cpp$pi_gamma), ref$pi_gamma, tolerance = 1e-8)
  }
})

test_that("F and Lambda updates match per-observation references", {
  set.seed(4)
  n <- 25; q <- 4; m <- 2
  E <- matrix(rnorm(n * q), n, q)
  psi <- matrix(rexp(n * q), n, q)
  Lambda <- matrix(rnorm(q * m), q, m)
  M0 <- matrix(rnorm(n * m), n, m)
  W <- solve(rand_spd(m))
  set.seed(9)
  Fc <- FMGPT:::update_F_cpp(E, psi, Lambda, M0, W, FALSE)
  set.seed(9)
  Fr <- t(vapply(seq_len(n), function(i) {
    P <- crossprod(Lambda, Lambda * psi[i, ]) + W
    h <- crossprod(Lambda, psi[i, ] * E[i, ]) + W %*% M0[i, ]
    ref_rmvn_canonical(P, drop(h))
  }, numeric(m)))
  expect_equal(Fc, Fr, tolerance = 1e-8)
  # shared precision path (all continuous) must give the same draws
  psi_s <- matrix(rep(c(2, 1, 0.5, 3), each = n), n, q)
  set.seed(10)
  Fs <- FMGPT:::update_F_cpp(E, psi_s, Lambda, M0, W, TRUE)
  set.seed(10)
  Fn <- FMGPT:::update_F_cpp(E, psi_s, Lambda, M0, W, FALSE)
  expect_equal(Fs, Fn, tolerance = 1e-8)

  phi <- matrix(rgamma(q * m, 2, 1), q, m)
  eta <- cumprod(c(1.5, 2))
  set.seed(11)
  Lc <- FMGPT:::update_Lambda_cpp(E, psi, Fc, phi, eta, rep(FALSE, q))
  set.seed(11)
  Lr <- t(vapply(seq_len(q), function(k) {
    P <- crossprod(Fc, Fc * psi[, k]) + diag(phi[k, ] * eta)
    ref_rmvn_canonical(P, drop(crossprod(Fc, psi[, k] * E[, k])))
  }, numeric(m)))
  expect_equal(Lc, Lr, tolerance = 1e-8)
})

test_that("CRT update of r matches the reference", {
  set.seed(5)
  y <- rnbinom(60, size = 4, mu = 3)
  theta <- rnorm(60, -0.3)
  set.seed(13)
  rc <- FMGPT:::update_r_cpp(y, theta, 4, 2, 0.5)
  set.seed(13)
  L <- 0
  for (i in seq_along(y)) for (t in seq_len(y[i])) L <- L + (runif(1) < 4 / (4 + t - 1))
  rr <- rgamma(1, 2 + L, rate = 0.5 + sum(log1p(exp(theta))))
  expect_equal(rc, rr)
})

test_that("Polya-Gamma sampler has the exact first two moments", {
  set.seed(6)
  n <- 4e4
  for (h in c(0.6, 1, 4.3, 17)) {
    z <- 1.7
    x <- FMGPT:::rpg(rep(h, n), rep(z, n))
    mu <- h / (2 * z) * tanh(z / 2)
    v <- h / (4 * z^3) * (sinh(z) - z) / cosh(z / 2)^2
    expect_lt(abs(mean(x) - mu), 4 * sqrt(v / n))
    expect_lt(abs(var(x) / v - 1), 0.05)
  }
})

test_that("adaptive step drops exactly the redundant factors and adds from the prior", {
  set.seed(8)
  sim <- simulate_fmgpt(n1 = 50, n2 = 60, n_regions = 1, genes_per_region = 3,
                        snps_per_gene = 3, q = 5, n_covariates = 2)
  pr <- fmgpt_priors()
  dat <- FMGPT:::prepare_data(sim$Y, sim$response_types, sim$grex_gwas, NULL, NULL, NULL,
                              NULL, sim$covariates, "factor", "full", FALSE)
  st <- FMGPT:::init_state(dat, pr, 4L)
  st$Lambda[, 2] <- 1e-4
  st$Lambda[, c(1, 3, 4)] <- 1
  keep_cols <- st$F_mat[, c(1, 3, 4)]
  st2 <- FMGPT:::adapt_factors(st, dat, pr, epsilon = 0.01, m_max = 5)
  expect_equal(ncol(st2$Lambda), 3)
  expect_equal(st2$F_mat, keep_cols)
  for (nm in c("phi", "b", "U_beta", "B", "alpha")) expect_equal(ncol(st2[[nm]]), 3)
  expect_equal(dim(st2$Omega), c(3, 3))
  expect_length(st2$vartheta, 3)
  st3 <- FMGPT:::adapt_factors(st2, dat, pr, epsilon = 0.01, m_max = 5)
  expect_equal(ncol(st3$Lambda), 4)
  for (nm in c("phi", "b", "U_beta", "B", "F_mat", "alpha")) expect_equal(ncol(st3[[nm]]), 4)
  expect_equal(dim(st3$Omega_inv), c(4, 4))
})
