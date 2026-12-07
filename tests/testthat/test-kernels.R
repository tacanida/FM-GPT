test_that("B block matches the dense-Kronecker reference (W = I and a general W)", {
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

test_that("collapsed B block matches an R reference and exact enumeration", {
  set.seed(3)
  n <- 40; p <- 4; m <- 3
  X <- matrix(rnorm(n * p), n, p) + 0.5 * rnorm(n)
  G <- matrix(rnorm(n * m), n, m) + X[, 1] %o% c(0.4, 0, -0.3)
  b <- matrix(rnorm(p * m, 0, 0.3), p, m)
  I <- c(1, 0, 1, 1)
  U <- matrix(rbinom(p * m, 1, 0.6), p, m)
  s2 <- 0.2; pi1 <- 0.4; pi2 <- 0.6
  Sxx <- crossprod(X); Sxg <- crossprod(X, G)
  set.seed(42)
  cpp <- FMGPT:::update_B_collapsed_cpp(Sxx, Sxg, b, I, U, s2, pi1, pi2)
  # R reference with the same random-number calls, and the PIP by enumerating
  # (I_j, U_j.) with the marginal likelihood of r_jl ~ N(0, c + c^2 s2 U_jl I_j)
  set.seed(42)
  B <- b * U * I
  pip <- numeric(p)
  for (j in seq_len(p)) {
    cj <- Sxx[j, j]
    r <- Sxg[j, ] - Sxx[j, ] %*% B + cj * B[j, ]
    cfg <- as.matrix(expand.grid(rep(list(0:1), m)))
    lw <- c(log(1 - pi1) + sum(dnorm(r, 0, sqrt(cj), log = TRUE)),
            apply(cfg, 1, function(u) log(pi1) + sum(u * log(pi2) + (1 - u) * log(1 - pi2)) +
                    sum(dnorm(r, 0, sqrt(cj + cj^2 * s2 * u), log = TRUE))))
    w <- exp(lw - max(lw)); w <- w / sum(w)
    pip[j] <- sum(w[-1][rowSums(cfg) > 0])
    pI <- sum(w[-1])
    I[j] <- as.numeric(runif(1) < pI)
    for (l in seq_len(m)) {
      bf <- exp(-0.5 * log1p(cj * s2) + 0.5 * r[l]^2 * s2 / (1 + cj * s2))
      pu <- if (I[j] == 1) pi2 * bf / (1 - pi2 + pi2 * bf) else pi2
      U[j, l] <- as.numeric(runif(1) < pu)
      v <- s2 / (1 + cj * s2)
      b[j, l] <- if (I[j] == 1 && U[j, l] == 1) v * r[l] + sqrt(v) * rnorm(1) else sqrt(s2) * rnorm(1)
    }
    B[j, ] <- I[j] * U[j, ] * b[j, ]
  }
  expect_equal(as.numeric(cpp$pip_rb), pip, tolerance = 1e-10)
  expect_equal(as.numeric(cpp$I_beta), I)
  expect_equal(cpp$U_beta, U)
  expect_equal(cpp$b, b, tolerance = 1e-10)
  expect_equal(cpp$B, B, tolerance = 1e-10)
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
  ref_F <- function(psi) {
    t(vapply(seq_len(n), function(i) {
      P <- crossprod(Lambda, Lambda * psi[i, ]) + W
      h <- crossprod(Lambda, psi[i, ] * E[i, ]) + W %*% M0[i, ]
      ref_rmvn_canonical(P, drop(h))
    }, numeric(m)))
  }
  none <- integer(0)
  all_cols <- seq_len(q) - 1L   # 0-based column indices
  # every phenotype with individual weights
  set.seed(9)
  Fc <- FMGPT:::update_F_cpp(E, psi, Lambda, M0, W, none, all_cols)
  set.seed(9)
  Fr <- ref_F(psi)
  expect_equal(Fc, Fr, tolerance = 1e-8)
  # shared precision path (all continuous) must give the same draws
  psi_s <- matrix(rep(c(2, 1, 0.5, 3), each = n), n, q)
  set.seed(10)
  Fs <- FMGPT:::update_F_cpp(E, psi_s, Lambda, M0, W, all_cols, none)
  set.seed(10)
  Fn <- FMGPT:::update_F_cpp(E, psi_s, Lambda, M0, W, none, all_cols)
  expect_equal(Fs, Fn, tolerance = 1e-8)
  # mixed: columns 1 and 3 shared (continuous), 2 and 4 individual (Polya-Gamma)
  psi_m <- psi
  psi_m[, c(1, 3)] <- rep(c(2, 0.5), each = n)
  set.seed(12)
  Fm <- FMGPT:::update_F_cpp(E, psi_m, Lambda, M0, W, c(0L, 2L), c(1L, 3L))
  set.seed(12)
  expect_equal(Fm, ref_F(psi_m), tolerance = 1e-8)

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
  for (t in seq_len(max(y))) L <- L + rbinom(1, sum(y >= t), 4 / (4 + t - 1))
  rr <- rgamma(1, 2 + L, rate = 0.5 + sum(log1p(exp(theta))))
  expect_equal(rc, rr)
  # one binomial per count level has the same distribution as one Bernoulli
  # per unit of count (the form in the derivation)
  set.seed(14)
  rate <- 0.5 + sum(log1p(exp(theta)))
  a <- replicate(4000, FMGPT:::update_r_cpp(y, theta, 4, 2, 0.5))
  b <- replicate(4000, rgamma(1, 2 + sum(runif(sum(y)) < 4 / (4 + sequence(y) - 1)), rate = rate))
  expect_gt(ks.test(a, b)$p.value, 0.001)
  expect_lt(abs(mean(a) - mean(b)), 4 * sqrt((var(a) + var(b)) / 4000))
})

test_that("ridge move of (r, mu) keeps mu + log r and targets its conditional", {
  skip_if_not_installed("coda")
  set.seed(7)
  n <- 150
  y <- rnbinom(n, size = 3, mu = 4)
  eta <- rnorm(n, 0, 0.5)
  c1 <- 2; c2 <- 0.5; mu_var <- 4
  r <- 3; mu <- log(4 / 3)
  delta <- mu + log(r)
  S <- 20000
  lr <- numeric(S)
  for (s in seq_len(S)) {
    rm <- FMGPT:::update_r_ridge_cpp(y, eta, r, mu, c1, c2, mu_var)
    r <- rm[1]; mu <- rm[2]
    lr[s] <- log(r)
  }
  expect_equal(mu + log(r), delta)
  # target on l = log r, by quadrature, from the n-level likelihood
  grid <- seq(min(lr) - 1, max(lr) + 1, length.out = 4000)
  lp <- vapply(grid, function(l) {
    sum(dnbinom(y, size = exp(l), prob = 1 - plogis(delta - l + eta), log = TRUE)) +
      dgamma(exp(l), c1, c2, log = TRUE) + l + dnorm(delta - l, 0, sqrt(mu_var), log = TRUE)
  }, 0)
  w <- exp(lp - max(lp)); w <- w / sum(w)
  m <- sum(w * grid)
  v <- sum(w * (grid - m)^2)
  ess <- coda::effectiveSize(lr)
  expect_gt(ess, S / 20)
  expect_lt(abs(mean(lr) - m), 4 * sqrt(v / ess))
  expect_lt(abs(var(lr) / v - 1), 0.1)
  expect_lt(abs(mean(lr > m + sqrt(v)) - sum(w[grid > m + sqrt(v)])), 0.02)
})

test_that("Polya-Gamma samplers have the exact first two moments", {
  set.seed(6)
  n <- 4e4
  for (sampler in c("series", "hybrid")) for (h in c(0.6, 1, 4.3, 17)) for (z in c(0.03, 1.7, 30)) {
    x <- FMGPT:::rpg(rep(h, n), rep(z, n), sampler)
    mu <- h / (2 * z) * tanh(z / 2)
    v <- h / (4 * z^3) * (sinh(z) - z) / cosh(z / 2)^2
    info <- paste(sampler, "h =", h, "z =", z)
    expect_true(all(x > 0), info = info)
    expect_lt(abs(mean(x) - mu), 4 * sqrt(v / n), label = info)
    expect_lt(abs(var(x) / v - 1), 0.05, label = info)
  }
})

test_that("series Polya-Gamma sampler agrees with exact Devroye draws", {
  set.seed(8)
  n <- 2e5
  # integer shapes, where Devroye's sampler is exact; z = 0.04 and 0.06 sit on
  # either side of the switch between the Taylor and tanh forms of the moments
  for (h in c(2, 5, 15)) for (z in c(0, 0.04, 0.06, 1.5, 6, 40)) {
    a <- FMGPT:::rpg_series_cpp(rep(h, n), rep(z, n))
    b <- pg::rpg_devroye(rep(h, n), rep(z, n))
    info <- paste("h =", h, "z =", z)
    expect_gt(suppressWarnings(ks.test(a, b)$p.value), 1e-3, label = info)
    sk <- function(x) mean((x - mean(x))^3) / sd(x)^3
    expect_lt(abs(sk(a) - sk(b)), 0.05, label = info)
  }
})

test_that("adaptive step drops exactly the redundant factors and adds from the prior", {
  set.seed(8)
  sim <- simulate_fmgpt(n1 = 50, n2 = 60, n_regions = 1, genes_per_region = 3,
                        snps_per_gene = 3, q = 5, n_covariates = 2)
  pr <- fmgpt_priors()
  dat <- FMGPT:::prepare_data(sim$Y, sim$response_types, sim$grex_gwas, NULL, NULL, NULL,
                              NULL, sim$covariates, "factor", FALSE)
  st <- FMGPT:::init_state(dat, pr, 4L)
  st$Lambda[, 2] <- 1e-4
  st$Lambda[, c(1, 3, 4)] <- 1
  keep_cols <- st$F_mat[, c(1, 3, 4)]
  st2 <- FMGPT:::adapt_factors(st, dat, pr, epsilon = 0.01, m_max = 5)
  expect_equal(ncol(st2$Lambda), 3)
  expect_equal(st2$F_mat, keep_cols)
  for (nm in c("phi", "b", "U_beta", "B", "alpha")) expect_equal(ncol(st2[[nm]]), 3)
  expect_length(st2$vartheta, 3)
  st3 <- FMGPT:::adapt_factors(st2, dat, pr, epsilon = 0.01, m_max = 5)
  expect_equal(ncol(st3$Lambda), 4)
  for (nm in c("phi", "b", "U_beta", "B", "F_mat", "alpha")) expect_equal(ncol(st3[[nm]]), 4)
})

test_that("blocked pi2 / s2 draw changes only the entries outside the likelihood", {
  set.seed(5)
  p <- 6; m <- 3
  st <- list(b = matrix(rnorm(p * m), p, m), I_beta = c(1, 0, 1, 0, 1, 1),
             U_beta = matrix(rbinom(p * m, 1, 0.5), p, m), s2 = 0.3, pi2 = 0.4)
  st$B <- st$b * st$U_beta * st$I_beta
  pr <- list(pi2_beta = c(2, 3), s2_shape = 2, s2_rate = 1)
  new <- FMGPT:::update_gene_hyper_blocked(st, pr)
  on <- st$U_beta == 1 & st$I_beta == 1
  expect_identical(new$B, st$B)
  expect_identical(new$b[on], st$b[on])
  expect_equal(new$U_beta[st$I_beta == 1, ], st$U_beta[st$I_beta == 1, ])
  expect_false(isTRUE(all.equal(new$b[!on], st$b[!on])))
  # pi2 and s2 are drawn from the included entries only
  n_U <- sum(st$U_beta[st$I_beta == 1, ])
  set.seed(9)
  a <- FMGPT:::update_gene_hyper_blocked(st, pr)
  set.seed(9)
  pi2 <- rbeta(1, 2 + n_U, 3 + m * 4 - n_U)
  expect_equal(a$pi2, pi2)
})
